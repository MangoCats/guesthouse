"""The designs say what facts.py says, and facts.py says what the report says.   python -m pytest groundwater/test_facts.py -q"""
import pathlib
import re
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'groundwater'))
import facts  # noqa: E402


@pytest.mark.parametrize('name', facts.SAYS)
def test_design_says_the_current_figures(name):
    p = ROOT / name
    if not p.exists():
        pytest.skip('not in this copy')
    t = p.read_text(encoding='utf8').replace('\\"', '"')
    assert not [s for s in facts.SAYS[name] if s not in t]
    assert not [s for s in facts.STALE if re.search(s, t)]


def test_facts_match_the_report():
    row = next(l for l in (ROOT / 'groundwater/out/groundwater_report.md').read_text(encoding='utf8').splitlines() if 'held 30 days running' in l).split('|')
    alone, albany = ([int(v) for v in re.findall(r'\d+', c)] for c in row[2:4])
    assert all(abs(a - b) <= 1 for a, b in zip(albany + alone, facts.BEST + facts.READINGS_ONLY))
