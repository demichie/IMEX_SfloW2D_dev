import numpy as np
from linecache import getline
import sys , os
import csv


if len(sys.argv)==2: 
 
    VTfile = sys.argv[1]
    os.path.isfile(VTfile) 

# print(VTfile)

idx = []
thickness =[]
dyn_pressure = []

with open(VTfile) as csv_file:
    csv_reader = csv.reader(csv_file, delimiter=' ', 
                        skipinitialspace=True)

    line_count = 0
    for row in csv_reader:
        if line_count == 0:
            # print(f'Column names are {", ".join(row)}')
            line_count += 1
        else:
            # print(row[0],row[1],row[2])
            idx.append(row[0])
            thickness.append(row[1])
            dyn_pressure.append(row[2])
            line_count += 1
    # print(f'Processed {line_count} lines.')

# print(idx)

thickness_unique = np.unique(thickness)
# print(thickness_unique)

for j in range(len(thickness_unique)):

    # print(str(float(thickness_unique[j])))
    res_list = [i for i in range(len(thickness)) if thickness[i] == thickness_unique[j]] 

    counter = 0
    for l in res_list:
        source1 = VTfile.replace(".txt", "_"+idx[l]+".asc")
        # print(source1)
        # print(float(dyn_pressure[l])) 
        hdr = [getline(source1, i) for i in range(1,7)]
        values = [float(h.split(" ")[-1].strip()) \
          for h in hdr]
        cols,rows,lx,ly,cell,nd = values
        xres = cell
        yres = cell * -1

        # Load the dem into a numpy array
        arr = np.loadtxt(source1, skiprows=6)
        if ( counter == 0 ):
            arr_new = arr
        arr_new[arr==1] = counter 
        counter += 1
        
        
    header = "ncols     %s\n" % cols
    header += "nrows    %s\n" % rows
    header += "xllcorner " + str(lx) +"\n"
    header += "yllcorner " + str(ly) +"\n"
    header += "cellsize " + str(cell) +"\n"
    header += "NODATA_value -9999\n"

    output_full = VTfile.replace(".txt", "_thick"+ str(float(thickness_unique[j]))+".asc")
    output_full = output_full.replace("VT","vt")
    np.savetxt(output_full, arr_new, header=header, fmt='%i',comments='')

        





