"""Local per-process memory ceiling for the sector workers."""
import ctypes as ct
import os,time,sys,threading
def memory():
    M=(ct.c_ulonglong*8)();M[0]=64
    assert ct.windll.kernel32.GlobalMemoryStatusEx(M)
    return M[2]/2**30
def usage():
    A=(ct.c_ulonglong*10)()
    A[0]=80
    ok=ct.windll.psapi.GetProcessMemoryInfo(ct.c_void_p(-1),ct.byref(A),80)
    assert ok
    return A[2]/2**20,A[9]/2**20
keep=None
def install(mib=960):
    if os.name!='nt':return
    global keep
    k=ct.windll.kernel32
    k.CreateJobObjectW.restype=ct.c_void_p
    job=ct.c_void_p(k.CreateJobObjectW(None,None))
    data=(ct.c_ulonglong*18)()
    # JOBOBJECT_EXTENDED_LIMIT_INFORMATION on Windows x64. Job limit flags
    # offset 16, process private bytes limit offset 112.
    data[2]=0x100
    data[14]=mib*2**20
    assert ct.sizeof(ct.c_void_p)==8
    success=k.SetInformationJobObject(job,9,ct.byref(data),ct.sizeof(data)) and k.AssignProcessToJobObject(job,ct.c_void_p(-1))
    if success:keep=job
    else:k.CloseHandle(job)
    def check():
        while True:
            time.sleep(.5)
            rss,private=usage()
            if max(rss,private)>mib-25:
                print('Memory cutoff',rss,private,flush=True)
                os._exit(73)
    threading.Thread(target=check,daemon=True).start()
    print('guard',mib,bool(success),usage(),memory(),flush=True)
if __name__=='__main__':
    install()
    import v20rfseven_batch
    print('resident',usage(),flush=True)

