"""Tests for scripts/check_limitations_figures.py (#289): the real files pass, and each side changing alone fails."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("check_limitations_figures", ROOT / "scripts/check_limitations_figures.py")
chk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chk)


def test_real_limitations_and_reports_agree():
    assert chk.check() == []


def _fixture(tmp_path, prose_text, report_text):
    (tmp_path / "docs").mkdir()
    (tmp_path / "reports").mkdir()
    prose = tmp_path / "docs" / "limitations.md"
    prose.write_text(prose_text)
    rep = tmp_path / "reports" / "r.md"
    rep.write_text(report_text)
    figs = [("0.978 / 0.971", "reports/r.md", "0.978 (0.98) | 0.971 (0.98)", "fixture")]
    return prose, figs


def test_prose_out_of_step_with_report_fails(tmp_path):
    prose, figs = _fixture(tmp_path, "old text 0.988", "0.978 (0.98) | 0.971 (0.98)")
    probs = chk.check(prose_path=prose, root=tmp_path, figures=figs)
    assert any("prose lacks" in p for p in probs)


def test_report_changed_alone_fails(tmp_path):
    prose, figs = _fixture(tmp_path, "0.978 / 0.971", "a new regression: 0.975 (0.98) | 0.971 (0.98)")
    probs = chk.check(prose_path=prose, root=tmp_path, figures=figs)
    assert any("lacks" in p and "reports/r.md" in p for p in probs)


def test_matching_fixture_passes(tmp_path):
    prose, figs = _fixture(tmp_path, "0.978 / 0.971", "0.978 (0.98) | 0.971 (0.98)")
    assert chk.check(prose_path=prose, root=tmp_path, figures=figs) == []
