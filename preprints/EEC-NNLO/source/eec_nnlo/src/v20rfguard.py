"""Guard a single intermediate symbolic contraction against large local memory growth."""
import os,sys,time,threading,psutil
def guard(limit_mb=1050):
    """Check only this Python process. A caller should checkpoint completed units."""
    p=psutil.Process()
    def loop():
        while True:
            rss=p.memory_info().rss
            if rss>limit_mb*1024**2:
                print('local contraction limit',rss//1048576,'MiB',flush=True)
                os._exit(78)
            time.sleep(.5)
    threading.Thread(target=loop,daemon=True).start()
