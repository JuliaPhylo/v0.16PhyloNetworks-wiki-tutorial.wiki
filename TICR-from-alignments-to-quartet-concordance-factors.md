[TICR](http://crsl4.github.io/PhyloNetworks.jl/latest/man/ticr_howtogetQuartetCFs/#TICR-pipeline-1) facilitates parallel analyses of all loci, using several machines in a cluster,
to handle very many genes, and many loci (very many quartets).
TICR can define recombinational loci with [MDL](https://academic.oup.com/gbe/article/doi/10.1093/gbe/evr013/577179), if the alignment is very long
(like one chromosome), but we do not cover this first step here.
We assume that loci are already given.
<!-- and that any recombination event within a locus did not change the tree topology at that locus.-->
We are showing here the commands and results for the analysis of
the data set in `baseline.gamma0.3_n30`.

Go to:

- the [data](https://github.com/JuliaPhylo/v0.16PhyloNetworks-wiki-tutorial/wiki/The-Data)
- gene trees with [MrBayes](https://github.com/JuliaPhylo/v0.16PhyloNetworks-wiki-tutorial/wiki/Gene-Trees-MrBayes)
- combining gene trees samples to get concordance factors:
  [BUCKy](https://github.com/JuliaPhylo/v0.16PhyloNetworks-wiki-tutorial/wiki/Quartet-CF-BUCKy)
- species tree from quartet CFs:
  [Quartet MaxCut](https://github.com/JuliaPhylo/v0.16PhyloNetworks-wiki-tutorial/wiki/Species-tree-from-quartet-CFs-QMC)
- gene trees and species tree with
  [RAxML](https://github.com/JuliaPhylo/v0.16PhyloNetworks-wiki-tutorial/wiki/Gene-Trees-RAxML)
   & ASTRAL

<!-- change prompt to simplify screen output: export PS1="$ " -->
