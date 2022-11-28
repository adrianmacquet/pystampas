import csv
import argparse
import sys
import numpy as np

def isPower (x, y): 
     
    # test conditions
    if (x == 1): 
        return (y == 1) 
         
    # Repeatedly compute 
    pow = 1
    while (pow < y): 
        pow = pow * x 
 
    # return
    return (pow == y) 

def compute_factors (hrss0, hrss50p, nb, width): 
    if isPower(10, width) == False:
        print("Oops! range should be a power of 10.  Try again...")
        exit(1)
#    print(type(width))
#    print(type(np.sqrt(width)))
#    print(type(hrss50p))
#    print(type(hrss0))

    # alpha = (hrss / hrss0)**2
    hrss_min=hrss50p/np.sqrt(width)
    hrss_max=hrss50p*np.sqrt(width)
#    print('hrss min:', hrss_min, 'hrss_max:', hrss_max)

    alpha_min=(hrss_min/hrss0)**2
    alpha_max=(hrss_max/hrss0)**2
#    print('alpha min:', alpha_min, 'alpha_max:', alpha_max)

    alpha=np.logspace(np.log10(alpha_min), np.log10(alpha_max), nb)
    return alpha

def parse_input():
    """Parse user arguments.
    
    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """
    parser = argparse.ArgumentParser(description='parse!')

    parser.add_argument('file', type=str, \
                        help='Path to file containing wvf,hrss_nom,hrss_50')

    parser.add_argument('Nb', type=float, \
                        help='nb of alphas')

    parser.add_argument('R', type=float, \
                        help='hrss range in power of 10')

    args=parser.parse_args()

    return args

def format_output(name, alphas):
    nb=alphas.size
 
    s=name + ": [ "
    for i in range(nb-1):
        s=s+"{:.2e}".format(alphas[i]) + " , "
    s=s+"{:.2e}".format(alphas[nb-1]) + " ] "
 
    return s



args = parse_input()

print(args)

width=float(args.R)
nb=int(args.Nb)

f=open("new_factors.txt", "w")

with open(args.file, 'r') as file:
    csvreader = csv.reader(file)
    for row in csvreader:
        print(row)
        name=row[0]
        hrss_nom=float(row[1])
        hrss_50=float(row[2])
        
        #    print(name)
        #    print(hrss_nom)
        #    print(hrss_50)
        #    print(nb)
        #    print(width)
        alphas = compute_factors(hrss_nom, hrss_50, nb, width)
        print(alphas)

        s=format_output(name,alphas)

        #        np.savetxt(f, name,np.flip(alphas.reshape(1, alphas.shape[0])),fmt=fmt)
        f.write(s)
        f.write('\n')
        
f.close()



