### Operating System

We will support Linux and Mac during the workshop.
Julia runs on Windows, but far less smoothly so Windows support is not guaranteed.
[JuliaBox](http://juliabox.com) is an online alternative that does *not* require
any installation (see below).

### Software installation

Please install these, prior to the workshop:

- [R](https://cran.r-project.org) (for TICR test)

- R package [phylolm](https://github.com/lamho86/phylolm) which you can install from within
  R like this: `install.packages("phylolm")`.

- the [TICR pipeline](https://github.com/nstenz/TICR) will be demonstrated,
  but there will not be enough time to run the
  full analysis of a large data set. Running it requires the prior installation of
  [MrBayes](http://mrbayes.sourceforge.net/download.php),
  [BUCKy](http://www.stat.wisc.edu/~ane/bucky/downloads.html),
  [RAxML](https://github.com/stamatak/standard-RAxML)
  and [Quartet MaxCut](http://research.haifa.ac.il/~ssagi/software/QMCN.tar.gz).


### Can I bring and analyze my own data?

Definitely.

The upstream analyses can take a while, typically longer than the duration of the workshop
(except for very few taxa), so we recommend that you run MrBayes + BUCKy or RAxML + ASTRAL
prior to the workshop and bring their results, that is:
- either a table of concordance factors and a first (rough) estimate of a species tree
- or a list of gene trees, a first (rough) estimate of a species tree, and a list of files
  containing bootstrap trees, one for each gene.

See pages on this topic for scripts and detailed instructions to get there.

To analyze your data during the timeframe of the workshop,
we recommend less than 30 taxa. Tools for multiple alleles are available,
but for now they have not been optimized (they're slow!) and not thouroughly tested yet
(more on this in the next release!).

