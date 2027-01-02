"""The CMU part and the curved-wall house stay apart, and check.py knows which file belongs where.   python -m pytest test_areas.py -q"""
import ast
import os
import re

import pytest

import check

ROOT = check.ROOT
CURVED_DIRS = {d for d in os.listdir(ROOT) if os.path.isdir(os.path.join(ROOT, d)) and not d.startswith(('.', '_')) and d not in check.CMU}


def _py(area):
    return sorted(f for f in check.files()[area] if f.endswith('.py'))


def _tree(path):
    with open(os.path.join(ROOT, path), encoding='utf8') as f:
        return ast.parse(f.read())


@pytest.mark.parametrize('area', check.CMU)
def test_cmu_part_uses_no_curved_code(area):
    for path in _py(area):
        for n in ast.walk(_tree(path)):
            names = [a.name for a in n.names] if isinstance(n, ast.Import) else [n.module or ''] if isinstance(n, ast.ImportFrom) and not n.level else []
            for name in names:
                top = name.split('.')[0]
                own = os.path.exists(os.path.join(ROOT, area, top + '.py'))            # cmu-e has a plumbing.py of its own
                assert own or top not in CURVED_DIRS, f'{path}: imports {name}'
            if isinstance(n, ast.Call):
                # os.path.join(HERE, '..', 'site', 'site_survey.pdf'): the survey is the one file both parts read
                words = [a.value for a in n.args if isinstance(a, ast.Constant) and isinstance(a.value, str)]
                if '..' in words and words[words.index('..') + 1:]:
                    after = words[words.index('..') + 1:]
                    assert after[0] not in CURVED_DIRS or '/'.join(after) == check.SURVEY, f'{path}: reads {"/".join(after)}'


def test_curved_part_uses_no_cmu_code():
    for path in _py('curved'):
        with open(os.path.join(ROOT, path), encoding='utf8') as f:
            text = f.read()
        assert not re.search(r'\bcmu(2|-e|-e-porch)?[/\\]|\b(cmu2?|groundwater)\.|[\'"](cmu(2|-e|-e-porch)?|groundwater)[\'"]', text), path


@pytest.mark.parametrize('path,area', [
    ('cmu2/design.py', 'cmu2'), ('cmu-e/notes/structure.md', 'cmu-e'), ('cmu-e-porch/study.py', 'cmu-e-porch'), ('cmu2/out/cmu2_report.md', None),
    ('groundwater/facts.py', 'groundwater'), ('shared/geometry.py', 'curved'), ('app/adu.db', 'curved'), ('gen_all.py', 'curved'),
    ('blend/gen_blend.py', 'curved'), ('blend/Mark10.blend', None), ('opts/models.js', None), ('check.py', None)])
def test_area_of(path, area):
    assert check.area_of(path) == area


def test_notes_cause_no_build(tmp_path, monkeypatch):
    monkeypatch.setattr(check, 'ROOT', str(tmp_path))
    (tmp_path / 'cmu2').mkdir()
    code, note = tmp_path / 'cmu2/design.py', tmp_path / 'cmu2/NOTES.md'
    code.write_text('A = 1\n')
    note.write_text('one\n')
    paths = {'cmu2/design.py', 'cmu2/NOTES.md'}
    both = lambda: [check.stamp('cmu2', w, paths) for w in ('tests', 'build')]
    first = both()
    note.write_text('two\n')
    second = both()
    assert first[0] != second[0] and first[1] == second[1]
    code.write_bytes(b'A = 1\r\n')                              # line ends alone are no change
    assert both() == second
    code.write_text('A = 2\n')
    assert both()[1] != second[1]


def test_every_test_is_in_one_part():
    parts = [f for p in check.split('curved') for f in p]
    assert sorted(parts) == sorted(f'tests/{f}' for f in os.listdir(os.path.join(ROOT, 'tests')) if f.startswith('test_') and f.endswith('.py'))
