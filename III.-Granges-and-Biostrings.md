# IRanges and GRanges

## Introduction to Genomic Ranges

```R
# install ERBS
install_github("genomicsclass/ERBS")

# load GM12878 and HepG2 objects from ERBS package
library(ERBS)
data(GM12878)
data(HepG2)

# inspect HepG2 GRanges object
class(HepG2)
HepG2
values(HepG2)

# seqnames extracts chromosome names
seqnames(HepG2)     # stored as type Rle
chr = seqnames(HepG2)
as.character(chr)    # view as character type

# make a table of numbers of sequences on each chromosome
table(chr)
table(chr)[1:24]    # restrict to autosomes, X and Y

# GRanges can be subsetted and ordered
HepG2[chr=="chr20",]
x = HepG2[order(HepG2),]
seqnames(x)     # demonstrate usefulness of Rle type
as.character(seqnames(x))
```
## Interval ranges: IRanges
```R
library(IRanges)
ir <- IRanges(5,10) #Create IRanges object 
start(ir)
end(ir)
width(ir)
?IRanges #Documentation

## Intra-Range Functions
shift(ir, -2) #right shift
narrow(ir, start = 2) #relative starts 
narrow(ir, end = 5) #relative end
flank(ir, width=3, start= TRUE, both = FALSE)
flank(ir, width=3, start= FALSE, both = FALSE)
flank(ir, width=3, start= TRUE, both = TRUE)

#Plot IRanges
plotir(ir,1)
polygon(c(start(ir)-.5,start(ir)-.5, end(ir)+.5, end(ir)+.5), c(-1,9,9,-1), col = rgb(1,0,0,.2), border = NA)
plotir(shift(ir,-2),2)
plotir(narrow(r,start=2),3)
plotir(flank(ir, width=3, start= TRUE, both = FALSE),5)

#Inter-Range Methods
ir <- IRanges(start = c(3,5,17), end = c(10,0,20))
range(ir)
reduce(ir)
gaps(ir)
disjoin(ir)
```
## Genomic Ranges: GRanges
```R
# Create G Range Object
library(GenomicRanges)
gr <- Granges('chr2', IRanges(start = c(5,10), end = c(35,45)), strangd = "+", seqlengths = c(chrZ-100L))
gr
shift(gr,10)
shift(gr,80) #overshoots range
trim(shift(gr,80))
mcols(gr)
mcols(gr)$value <- c(-1,4) #adjust values in gr
gr

# Granges Lists
gr2<- GRanges("chr2", IRanges(11:13,51:53))
mcols(gr)$value <- NULL
grl <- GrangesList(gr,gr2)
grl
length(grl)
grl[[1]]
mcols(grl)$value<- c(5,7)
grl

# Find Overlaps and %over%
gr1 <- GRanges("chr2", IRanges ( c(1,11,21,31,41), width =5))
gr2 <- GRanges("chr2", IRanges(c(19,33),c(38,35)))
fo <- findOverlaps(gr1,gr2)
fo
queryHits(fo)
subjectHits(fo)

gr1 %over% gr2 # finds overlaps
gr1[gr1 %over% gr2]
gr1 <- GRanges("chrZ",IRanges(1,10),strand="+")
gr2 <- GRanges("chrZ",IRanges(1,10),strand="-")
gr1 %over% gr2

#Rle and views classes
r <- Rle(c(1,1,1,0,0,-2,-2,-2,rep(-1,20)))
str(r)
as.numeric(r)

v <- Views(r, start=c(4,2), end=c(7,6))
str(v)
```

## Operating on GRanges
* **reduce(x)** produces a set of nonoverlapping ranges that cover all positions covered by x. This can be used to reduce complexity of a gene model with many transcripts, where we may just want the addresses of intervals known to be transcribed, regardless of transcript of residence.

* **disjoin(x)** produces a set of ranges that cover all positions covered by x, such that none of the ranges in the disjoin output overlaps any end points of intervals in x. This gives us the largest possible collection of contiguous intervals that are separated wherever the original set of intervals had an endpoint.

* **gaps(x)** produces a set of ranges covering the positions in [start(x), end(x)] that are not covered by any range in x. Given coding sequence addresses and exon intervals, this can be used to enumerate introns.

### Code: Operating on Simple Ranges
```R
ir <- IRanges(c(3, 8, 14, 15, 19, 34, 40),
  width = c(12, 6, 6, 15, 6, 2, 7))

#Let’s visualize ir and several intra-range operations.
par(mfrow=c(4,1), mar=c(4,2,2,2))
plotRanges(ir, xlim=c(0,60))
plotRanges(reduce(ir), xlim=c(0,60))
plotRanges(disjoin(ir), xlim=c(0,60))
plotRanges(gaps(ir), xlim=c(0,60))
```

### Code: Extension to GRanges
```R
library(GenomicRanges)
gir = GRanges(seqnames="chr1", ir, strand=c(rep("+", 4), rep("-",3)))

par(mfrow=c(4,1), mar=c(4,2,2,2))
plotGRanges(gir, xlim=c(0,60))
plotGRanges(resize(gir,1), xlim=c(0,60),col="green")
plotGRanges(flank(gir,3), xlim=c(0,60), col="purple")
plotGRanges(flank(gir,2,start=FALSE), xlim=c(0,60), col="brown")
```