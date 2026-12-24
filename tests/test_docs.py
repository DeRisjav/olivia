import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_api_reference_up_to_date():
    r = subprocess.run([sys.executable, os.path.join(ROOT, 'tools', 'gen_api_docs.py'), '--check'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr or r.stdout


def test_version_single_source():
    import olivia
    assert olivia.__version__.count('.') == 2


def test_no_comment_lines_in_code():
    import subprocess
    import tokenize
    files = subprocess.run(['git', 'ls-files', '*.py'], cwd=ROOT, capture_output=True, text=True).stdout.split()
    if not files:
        for d, _, fs in os.walk(ROOT):
            files += [os.path.relpath(os.path.join(d, f), ROOT) for f in fs if f.endswith('.py')]
    bad = []
    for f in files:
        with open(os.path.join(ROOT, f)) as fh:
            for t in tokenize.generate_tokens(fh.readline):
                if t.type == tokenize.COMMENT and not (t.start[0] == 1 and t.string.startswith('#!')):
                    bad.append(f'{f}:{t.start[0]}')
    assert not bad, 'comment lines found: ' + ', '.join(bad[:20])


def test_no_docstrings_in_code():
    import ast
    import subprocess
    files = subprocess.run(['git', 'ls-files', '*.py'], cwd=ROOT, capture_output=True, text=True).stdout.split()
    bad = []
    for f in files:
        tree = ast.parse(open(os.path.join(ROOT, f)).read())
        for node in [tree] + [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))]:
            if ast.get_docstring(node, clean=False) is not None:
                bad.append(f'{f}:{getattr(node, "lineno", 1)}')
    assert not bad, 'docstrings found: ' + ', '.join(bad[:20])


def test_results_table_columns_documented():
    from olivia.tables import COLUMN_NAMES
    txt = open(os.path.join(ROOT, 'docs', 'results-table.md')).read()
    missing = [c for c in COLUMN_NAMES if f'`{c}`' not in txt]
    assert not missing, 'columns missing from docs/results-table.md: ' + ', '.join(missing[:20])
