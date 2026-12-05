"""Triage refusals and manifest verification.

Triage's contract is that no named molecule gets a number without an interval and
a domain status. Provenance's contract is that a changed input FAILS verification
rather than warning. Both are tested by trying to violate them.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from oxtr_design_bench.modality import get  # noqa: E402
from oxtr_design_bench.provenance import manifest, verify  # noqa: E402
from oxtr_design_bench.tpp import load_tpp  # noqa: E402
from oxtr_design_bench.triage.rank import (Prediction, run as triage_run,  # noqa: E402
                                           selectivity_margin)

DRUGS = ["CC(=O)Nc1ccc(O)cc1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
         "COc1ccc2cc(ccc2c1)C(C)C(=O)O", "CC(=O)Oc1ccccc1C(=O)O"]


@pytest.fixture
def sm():
    return get("small_molecule")


@pytest.fixture
def tpp():
    return load_tpp("tpps/tocolytic.yaml")


@pytest.fixture
def entities(sm):
    return sm.represent_many([{"smiles": s, "name": f"pub{i}"}
                              for i, s in enumerate(DRUGS)])


def _preds(entities, in_domain=True, interval=True, run_id="r1"):
    # The tocolytic profile's RANKING objectives are now its Tier A terms: the
    # Tier B/C ones lost their ranking authority, which is the point of the
    # redesign and is asserted in test_tpp.py.
    out = {o.name: {} for o in load_tpp("tpps/tocolytic.yaml").rank_objectives}
    for i, e in enumerate(entities):
        for j, name in enumerate(out):
            v = 7.0 + 0.5 * i + 0.1 * j
            out[name][e.identifier] = Prediction(
                value=v,
                lower=v - 0.6 if interval else None,
                upper=v + 0.6 if interval else None,
                in_domain=in_domain, sigma=0.36, run_id=run_id, model=name)
    return out


# -- triage -----------------------------------------------------------------
def test_in_domain_molecules_with_intervals_are_ranked(sm, tpp, entities):
    rep = triage_run(tpp, sm, entities, _preds(entities), gates={},
                     run_id="r1")
    assert len(rep.ranked) == len(entities)
    assert [r.rank for r in rep.ranked] == [1, 2, 3, 4]
    assert rep.abstention_rate == 0.0


def test_an_out_of_domain_molecule_abstains_rather_than_ranking_low(sm, tpp, entities):
    preds = _preds(entities)
    target = entities[0].identifier
    for name in preds:
        p = preds[name][target]
        preds[name][target] = Prediction(value=p.value, lower=p.lower,
                                         upper=p.upper, in_domain=False,
                                         run_id="r1", model=name,
                                         detail="nn_tc below the floor")
    rep = triage_run(tpp, sm, entities, preds, gates={}, run_id="r1")
    assert len(rep.abstained) == 1
    assert rep.abstained[0].identifier == target
    assert rep.abstained[0].rank is None
    assert rep.abstained[0].score is None
    ranked_ids = [r.identifier for r in rep.ranked]
    assert target not in ranked_ids


def test_a_missing_prediction_is_an_abstention_not_a_zero(sm, tpp, entities):
    preds = _preds(entities)
    # Drop one ranking objective for one molecule, whichever it is: the
    # profile decides the names, and the test is about the behaviour.
    first_objective = sorted(preds)[0]
    del preds[first_objective][entities[1].identifier]
    rep = triage_run(tpp, sm, entities, preds, gates={}, run_id="r1")
    abst = [r for r in rep.abstained if r.identifier == entities[1].identifier]
    assert abst, "a molecule without one objective must abstain"
    assert any("no prediction supplied" in s for s in abst[0].reasons)


def test_a_gated_out_molecule_is_removed_before_ranking(sm, tpp, entities):
    rep = triage_run(tpp, sm, entities, _preds(entities),
                     gates={"mw_max": 100.0}, run_id="r1")
    assert len(rep.gated_out) == len(entities)
    assert rep.ranked == []
    assert any("failed a hard gate" in m for m in rep.messages)


def test_an_unvalidated_flag_contributes_nothing_to_the_score(sm, tpp, entities):
    base = triage_run(tpp, sm, entities, _preds(entities), gates={}, run_id="r1")
    preds = _preds(entities)
    # Give the flag wildly different values; the ranking must not move.
    preds["pathway_bias"] = {
        e.identifier: Prediction(value=float(100 - i), in_domain=True, run_id="r1",
                                 model="pathway_bias")
        for i, e in enumerate(entities)}
    withflag = triage_run(tpp, sm, entities, preds, gates={}, run_id="r1")
    assert ([r.identifier for r in base.ranked]
            == [r.identifier for r in withflag.ranked])
    assert [r.score for r in base.ranked] == [r.score for r in withflag.ranked]
    assert "pathway_bias" in withflag.ranked[0].flags
    assert withflag.ranked[0].flags["pathway_bias_validated"] is False
    assert any("UNVALIDATED until assay" in m for m in withflag.messages)


def test_the_report_states_the_abstention_rate(sm, tpp, entities):
    rep = triage_run(tpp, sm, entities, _preds(entities, in_domain=False),
                     gates={}, run_id="r1")
    assert rep.abstention_rate == 1.0
    assert any("nothing was ranked" in m.lower() for m in rep.messages)


def test_enumerated_molecules_are_redacted_by_default(sm, tpp):
    pep = get("peptide")
    from oxtr_design_bench.modality.peptide import OXYTOCIN_SEQ
    seed = pep.represent({"sequence": OXYTOCIN_SEQ, "name": "OT"})
    analogs = pep.propose(seed, 4, positions=[1], substitutions=["A", "V"])
    ptpp = load_tpp("tpps/pph_heat_stable.yaml")
    preds = {o.name: {a.identifier: Prediction(value=7.0, lower=6.5, upper=7.5,
                                               in_domain=True, run_id="r1",
                                               model=o.name)
                      for a in analogs}
             for o in ptpp.rank_objectives}
    rep = triage_run(ptpp, pep, analogs, preds, gates={}, run_id="r1",
                     redact=True, salt="s")
    assert all(r.redacted for r in rep.rows), (
        "anything the pipeline generated must be recorded as a hash, not a structure")
    for r in rep.rows:
        assert ">" not in r.identifier, "the identifier must not reveal the analog"


# -- selectivity margins ----------------------------------------------------
def test_a_margin_across_two_runs_is_refused():
    on = Prediction(7.5, in_domain=True, sigma=0.3, run_id="runA")
    off = Prediction(6.0, in_domain=True, sigma=0.4, run_id="runB")
    m = selectivity_margin(on, off)
    assert m.abstained
    assert "across two" in m.detail


def test_a_margin_uses_the_quadrature_sum_of_both_errors():
    on = Prediction(7.5, in_domain=True, sigma=0.3, run_id="r1")
    off = Prediction(6.0, in_domain=True, sigma=0.4, run_id="r1")
    m = selectivity_margin(on, off)
    assert m.value == pytest.approx(1.5)
    assert m.sigma == pytest.approx(0.5)
    assert m.upper - m.lower > 1.6, "the margin is less certain than either input"


def test_half_an_extrapolation_is_an_extrapolation():
    on = Prediction(7.5, in_domain=True, sigma=0.3, run_id="r1")
    off = Prediction(6.0, in_domain=False, sigma=0.4, run_id="r1")
    m = selectivity_margin(on, off)
    assert m.abstained
    assert "counter-target" in m.detail


# -- provenance -------------------------------------------------------------
def test_the_run_id_is_content_derived_not_timestamped(tmp_path, tpp):
    a = manifest.RunRecorder(tmp_path / "a", tpp=tpp, modality="small_molecule",
                             config={"x": 1}, command=["test"])
    a.seed("split", 42)
    b = manifest.RunRecorder(tmp_path / "b", tpp=tpp, modality="small_molecule",
                             config={"x": 1}, command=["test"])
    b.seed("split", 42)
    assert a.run_id == b.run_id, "same inputs must give the same run id"

    c = manifest.RunRecorder(tmp_path / "c", tpp=tpp, modality="small_molecule",
                             config={"x": 2}, command=["test"])
    c.seed("split", 42)
    assert c.run_id != a.run_id


def test_artifacts_are_stamped_with_the_run_id(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path, tpp=tpp, command=["test"])
    stamped = rec.stamp({"result": 1})
    assert stamped["run_id"] == rec.run_id
    assert stamped["manifest"] == manifest.MANIFEST_NAME


def test_verify_passes_on_an_untouched_run(tmp_path, tpp):
    data = tmp_path / "data.csv"
    data.write_text("smiles\nCCO\n", encoding="utf-8")
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    rec.dataset("input", path=data, role="input")
    out = tmp_path / "out" / "result.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec.stamp({"value": 1})), encoding="utf-8")
    rec.output(out, role="result")
    rec.write()

    rep = verify.verify(tmp_path / "out")
    # The repo's own working tree may legitimately be dirty while developing, so
    # tolerate that specific finding and require nothing else to fail.
    other = [f for f in rep.failures if "dirty" not in f.what
             and "code identity" not in f.what]
    assert not other, rep.summary()


def test_verify_fails_when_an_input_changes(tmp_path, tpp):
    data = tmp_path / "data.csv"
    data.write_text("smiles\nCCO\n", encoding="utf-8")
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    rec.dataset("input", path=data, role="input")
    rec.write()

    data.write_text("smiles\nCCC\n", encoding="utf-8")       # changed in place
    rep = verify.verify(tmp_path / "out")
    assert not rep.ok
    assert any("has changed" in f.what for f in rep.failures)


def test_verify_fails_when_a_recorded_input_disappears(tmp_path, tpp):
    source = tmp_path / "scores.csv"
    source.write_text("test input", encoding="utf-8")
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp)
    rec.dataset("scores", path=source)
    rec.write()

    source.unlink()
    rep = verify.verify(rec.out_dir)
    assert any(f.what == "dataset scores is gone" for f in rep.failures)


def test_relative_report_outside_the_run_directory_is_verified(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rec = manifest.RunRecorder(Path("out") / "compare")
    verdict = Path("out") / "verdict.md"
    verdict.write_text("report", encoding="utf-8")
    rec.output(verdict)
    rec.write()
    rep = verify.verify(rec.out_dir)
    assert rep.checked["outputs"] == 1
    assert all("output" not in f.what for f in rep.failures)

    verdict.write_text("changed report", encoding="utf-8")
    rep = verify.verify(rec.out_dir)
    assert any("has been modified" in f.what for f in rep.failures)


def test_verify_fails_when_an_output_is_edited(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    out = tmp_path / "out" / "result.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec.stamp({"value": 1})), encoding="utf-8")
    rec.output(out, role="result")
    rec.write()

    out.write_text(json.dumps({"value": 999, "run_id": rec.run_id}),
                   encoding="utf-8")
    rep = verify.verify(tmp_path / "out")
    assert not rep.ok
    assert any("modified since the run" in f.what for f in rep.failures)


def test_verify_fails_when_an_artifact_names_another_run(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    out = tmp_path / "out" / "result.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"value": 1, "run_id": "someone_elses_run"}),
                   encoding="utf-8")
    rec.output(out, role="result")
    rec.write()
    rep = verify.verify(tmp_path / "out")
    assert any("names a different run" in f.what for f in rep.failures)


def test_an_unhashed_model_is_a_failure(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    rec.model("mystery_forest")        # no path, no spec
    rec.write()
    rep = verify.verify(tmp_path / "out")
    assert any("never hashed" in f.what for f in rep.failures)


def test_a_missing_manifest_is_a_failure(tmp_path):
    rep = verify.verify(tmp_path / "nothing_here")
    assert not rep.ok
    assert any("no run_manifest" in f.what for f in rep.failures)


def test_checks_that_did_not_run_are_recorded(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    rec.not_run("controls", "no docking scores")
    rec.write()
    m = manifest.load(tmp_path / "out")
    assert any("controls" in c for c in m.checks_not_run)
    rep = verify.verify(tmp_path / "out")
    assert any("did not run" in f.what for f in rep.findings)


def test_no_hostname_or_username_is_recorded(tmp_path, tpp):
    rec = manifest.RunRecorder(tmp_path / "out", tpp=tpp, command=["test"])
    rec.write()
    text = (tmp_path / "out" / manifest.MANIFEST_NAME).read_text()
    doc = json.loads(text)
    env = doc["environment"]
    for key in ("hostname", "node", "user", "username", "home"):
        assert key not in env, (
            f"{key} identifies a person or machine without making the run any "
            f"more reproducible")
