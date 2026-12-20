"""Regression for case-folded checkpoint names, metadata and the six published S files."""
if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
import json
from unittest.mock import MagicMock,patch
import v20rfone_orders as o

def test_distinct_paths():
    names=[o.checkpoint_name(n,kind,c)for n in (1,2)for kind in o.families for c in range(len(o.colors))]
    assert len(set(k.casefold()for k in names))==len(names)==42
    for kind in o.families:
        for n in (1,2):
            c=o.colors.index('S')
            name=o.checkpoint_name(n,kind,c)
            assert name==f'N{n}_{kind}_S'
            assert (o.results/f'v20rfone_{name}.json').exists()
            assert len(o.run(n,kind,c)['b'])==6

def test_metadata():
    expected=dict(N=2,kind='pair',color='FFf')
    c=o.colors.index('FFf')
    with patch.object(o,'results',MagicMock()):
        path=o.results/'unused'
        path.exists.return_value=True
        path.read_text.return_value=json.dumps(expected)
        assert o.run(2,'pair',c)==expected
        for wrong in [dict(N=1),dict(kind='triple'),dict(color='FFF'),dict(color='Fff')]:
            path.read_text.return_value=json.dumps({**expected,**wrong})
            try:o.run(2,'pair',c)
            except ValueError as err:
                assert 'expected' in str(err)
            else:raise AssertionError(wrong)
if __name__=='__main__':
    test_distinct_paths()
    test_metadata()
    print('42 case-folded names, six S checkpoints and four mismatches passed')

