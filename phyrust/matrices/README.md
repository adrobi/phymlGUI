# Protein model parameters

The first 210 numeric values of each PAML/QMaker table are embedded in PhyRust. The first 190 entries form the strictly lower triangle in row order, followed by 20 stationary frequencies. State order is `ARNDCQEGHILKMFPSTWYV`. PhyRust normalizes the frequencies and scales the generator to unit mean substitution rate.

- `lg.dat` (**LG**): Le & Gascuel (2008), *An improved general amino acid replacement matrix*, Mol. Biol. Evol. 25:1307–1320.
- `wag.dat` (**WAG**): Whelan & Goldman (2001), *A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach*, Mol. Biol. Evol. 18:691–699.
- `jtt.dat` (**JTT**): Jones, Taylor & Thornton (1992), *The rapid generation of mutation data matrices from protein sequences*, Comput. Appl. Biosci. 8:275–282 (PAML normalization).
- `vt.dat` (**VT**): Müller & Vingron (2000), *Modeling amino acid replacement*, J. Comput. Biol. 7:761–776.
- `mtrev.dat` (**mtREV**): Adachi & Hasegawa (1996), *Model of amino acid substitution in proteins encoded by mitochondrial DNA*, J. Mol. Evol. 42:459–468.
- `cprev.dat` (**cpREV**): Adachi et al. (2000), *Plastid genome phylogeny and a model of amino acid substitution for proteins encoded by chloroplast DNA*, J. Mol. Evol. 50:348–358.
- `qpfam.dat` (**Q.pfam**): Minh, Dang, Vinh, Lanfear & Woodhams (2021), *QMaker: Fast and accurate method to estimate empirical models of protein evolution*, Syst. Biol. 70:1046–1060.

## Site-heterogeneous profile mixtures

Each line of `c10.dat`, `c20.dat`, and `c60.dat` contains a mixture weight followed by 20 amino-acid equilibrium frequencies in `ARNDCQEGHILKMFPSTWYV` order.

- `c10.dat` (**+C10**), `c20.dat` (**+C20**), and `c60.dat` (**+C60**): Quang, Gascuel & Lartillot (2008), *Empirical profile mixture models for phylogenetic reconstruction*, Bioinformatics 24:2317–2327.
