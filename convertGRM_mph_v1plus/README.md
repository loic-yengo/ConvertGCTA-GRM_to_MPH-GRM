This code is a special case of convertGRM that takes a truncated GRM focusing on relatives (typically GRM values > 0.05) and creates 5 different GRMs to family-based studies. 

The code generates 5 GRMs:  

(1) Standard GRM: *.grm.iid / *.grm.bin

(2) Additive-by-additive GRM (i.e. GRM^2): *.aa.grm.iid / *.aa.grm.bin

(3) Shared environmental effect GRM for all relatives (i.e., indicator of GRM>0.05): *.c.grm.iid / *.c.grm.bin

(4) Shared environmental effect GRM for nuclear families (i.e., indicator of GRM>0.35)  *.cplus.grm.iid / *.cplus.grm.bin

(5) Assortative mating component (i.e., GRM * log(GRM)/log(0.5)): *.am.grm.iid / *.am.grm.bin
