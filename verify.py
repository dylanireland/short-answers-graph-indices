# Runs the four programs, one for every section of the paper. Python 3, no packages. The last line has to be CONFIRMED.
import mad_product
import isi_energy
import distance_sums
import gain_graphs

for number, title, module in ((2, "average degrees of a graph and its complement", mad_product),
                              (3, "inverse sum indeg energy of trees", isi_energy),
                              (4, "decreasing functions of the distance", distance_sums),
                              (5, "gain graphs", gain_graphs)):
    print("Section %d, %s" % (number, title), flush=True)
    module.main()
print("CONFIRMED")
