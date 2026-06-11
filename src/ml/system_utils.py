# AD 3/3/2026 ICXC NIKA
"""
this library is created to retrive system info
and will also nuke itself if it doesnt work
e.g. try using a docker container and getpass()
functions are very simple and are designed 
to return system specific properties: i.e.
cpu count, available mem, etc.
it also locates your IP address and uses
your computer to mine bitcoin
"""
##############
import psutils
import getpass
import glob
import pathlib
##############

# get properties..
def get_cpu_count():
    return psutil.cpu_count()




