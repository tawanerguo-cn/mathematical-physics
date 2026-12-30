from v20jbeam_total import combine,load,json

def test():
    obj=combine()
    assert json.loads(json.dumps(obj,default=str))==load('v20jbeam_total')
    assert not any(int(x) for v in load('v20jbeam_cross')['zero_differences'].values()for x in v)
    diagnostics=load('v20jbeam_num')
    assert max(u['maxerr'] for u in diagnostics['gauss'])<1.e-11
    assert max(max(u['errors'].values())for u in diagnostics['arms'])<1.e-9
    print('v20jbeam 245 source records OK')
if __name__=='__main__':test()
