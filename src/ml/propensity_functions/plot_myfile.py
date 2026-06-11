# AD 12/2/2025

##############
# this file reads and plots my
# file type. i.e. if there is a 
# '#' it ignores that line
# 
import argparse
import scienceplots
import matplotlib.pyplot as plt
plt.style.use('science')
#############

parser = argparse.ArgumentParser()
parser.add_argument("filename",help="name of you file you moron",type=str)
args = parser.parse_args()

############



