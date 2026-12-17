# Protein model parameters

The first 210 numeric values of each PAML table are embedded in PhyRust. The first 190 entries form the strictly lower triangle in row order, followed by 20 stationary frequencies. State order is ARNDCQEGHILKMFPSTWYV. PhyRust normalizes the frequencies and scales the generator to unit mean substitution rate.

- [LG table](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/dat/lg.dat). Le and Gascuel (2008), [An improved general amino acid replacement matrix](https://doi.org/10.1093/molbev/msn067).
- [WAG table](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/dat/wag.dat). Whelan and Goldman (2001), [A general empirical model of protein evolution](https://doi.org/10.1093/oxfordjournals.molbev.a003851).
