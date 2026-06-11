"""
AD 4.9.2026 ICXC NIKA

this is my debug function... 
"""

class debugger:
  """
  I dont know why I like this so much

  """
  def __init__(self,msg:str,tp:bool=False):
    self.msg = msg
    self.to_print_flag = tp

  def db(cls,new_msg):
    if cls.to_print_flag:
      print(cls.msg,new_msg)
    return new_msg

