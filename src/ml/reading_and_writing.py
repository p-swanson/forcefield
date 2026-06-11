# AD 3/2/2026 ICXC NIKA
"""
this is a library for reading and writing
data.. since the feature data can get 
pretty annoying to deal with via RAM 
(try to subtract 6million x 200 array, I dare you)
i created these functions to store feature data

CHANGELOG
---------
THING | DATE
created | 3/2/26

"""
import datetime
from pathlib import Path

def to_csv(data_to_go=None,outname:str=None):
    """
    Write feature data to a ascii .csv file
    that is in fact, separated by commas with each new
    line representing a new particle.
    presumably you will write ht
    """
    import datetime
    from pathlib import Path
    ###############
    x = str(datetime.datetime.now())
    y = x.split()
    z = y[0].split("-")
    ###
    debug_msg = "# [ TO CSV ]:"
    feature_size = int(len(data_to_go[0])) # length of single feature vector
    if not outname:
        outname = f"feature_data_{"".join(z)}.csv"
    """ yeah dont really care tbh
    elif Path(outname).suffix != ".csv":
        outname = Path(outname).suffix
    """
    with open(outname,"w+") as ww:
        cnt = int(1)
        for val in data_to_go:
            for data in val:
                ww.write(f"{data}")
                if cnt % feature_size == 0:
                    ww.write("\n")
                else:
                    ww.write(",")
                cnt += 1
    return

