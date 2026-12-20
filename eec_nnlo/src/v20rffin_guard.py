"""Install the Windows Job Object limit for the RR command-line tools."""
import sys
import v20rfseven_guard as guard


def limit():
    if sys.platform=='win32' and not guard.keep:
        guard.install(980)
        if not guard.keep:
            raise RuntimeError('Windows private memory limit was not installed')


def usage():
    return guard.usage() if sys.platform=='win32' else None
