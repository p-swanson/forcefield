# AD 5/7/2026 ICXC NIKA
"""
series of helper functions for debugging
and handling files and stuff
"""
from pathlib import Path
import getpass,datetime

def try_getpass() -> str:
    """
    getpass.getuser() will fail when using a docker
    container where the PID and UID is not copied into
    the container. You can combat this yourself when
    pulling an image. BUT you dont have a choice if you
    are using someone elses (your uni or job) scheduling
    software. As it pulls it for you, and they probably
    dont transfer your UID.
    """
    try:
        uname = getpass.getuser()
    except Exception as exc:
        uname = "couldnt retrive username"
        pass
    return uname

def make_filename(filename:str=None) -> str:
  from pathlib import Path
  """
  check to see if filename exists
  then append indices to the name
  until theres no match...

  Parameters
  ----------
  :param filename: name of file to write to
  """
  # TODO: make pythonic
  if not filename:
    name = "out"
    suffix = ".txt"
    filename = name+suffix
  else:
    name = Path(filename).stem
    suffix = Path(filename).suffix
    filename = name+suffix

  #flag = True
  counter = int()

  while Path(filename).is_file():
    filename = f"{name}_{counter}{suffix}"
    counter += 1
    if counter > 10000:
      tmp ="""uhh.. you have over 10,000 files with the same name ...
            Im not going to help you out anymore ..."""
      raise Exception(tmp)

  return filename

class debugger:
  def __init__(self,msg:str,tp:bool=False):
    """
    Debug tool.

    Parameters
    ----------
    :param msg: Message to print
    :param tp: Prints message each time its called.
    """
    self.msg = msg
    self.to_print_flag = tp

  def db(cls,new_msg):
    if cls.to_print_flag:
      print(cls.msg,new_msg)
    return new_msg

############### get properties ###############
def get_cpu_count():
    try:
        out = psutil.cpu_count()
    except Exception as exc:
        print("GET CPU FAILED")
        out = "NAN"
    return out
