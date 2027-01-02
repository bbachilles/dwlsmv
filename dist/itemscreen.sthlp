{smcl}
{* Every Stata example in this file run 2027-01-01 at commit c056303c (0.11.0), source build, StataMP 18: rc 0 throughout. The R lines ran}{...}
{* 2026-12-30 with EGAnet 2.4.1 (CRAN) and 2.5.0 (GitHub, bce5f9a2), R 4.6.0: both give the links and scores of itemscreen on the}{...}
{* example data within 3e-6, and both treat items with more than seven categories as continuous by default. The rest of the comparison}{...}
{* with EGAnet (smoothing, extended BIC, rule for keeping an item) was read from version 2.5.0 (bce5f9a2). Recheck it at each release.}{...}
{* *! version 0.11.0  29dec2026}{...}
{vieweralsosee "dwlsmv" "help dwlsmv"}{...}
{vieweralsosee "efacompare" "help efacompare"}{...}
{viewerjumpto "Syntax" "itemscreen##syntax"}{...}
{viewerjumpto "Description" "itemscreen##description"}{...}
{viewerjumpto "Options" "itemscreen##options"}{...}
{viewerjumpto "Remarks" "itemscreen##remarks"}{...}
{viewerjumpto "Examples" "itemscreen##examples"}{...}
{viewerjumpto "Stored results" "itemscreen##results"}{...}
{viewerjumpto "References" "itemscreen##references"}{...}
{viewerjumpto "Author" "itemscreen##author"}{...}
{viewerjumpto "Acknowledgments" "itemscreen##acknowledgments"}{...}
{viewerjumpto "Also see" "itemscreen##alsosee"}{...}
{title:Title}

{p2colset 5 19 21 2}{...}
{p2col:{cmd:itemscreen} {hline 2}}Overlap between pairs of items, before a factor analysis{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:itemscreen} {varlist} {ifin}
[{cmd:,} {it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt gr:aph}}draw the network of the items{p_end}
{synopt:{opt label:s(string)}}labels for the items in the graph, one word or quoted phrase per item{p_end}
{synopt:{opt labs:ize(#)}}size of the labels, in points{p_end}
{synopt:{opt note(string)}}your own text under the graph{p_end}
{synopt:{opt name(string)}, {opt saving(string)}}as for {helpb twoway_options:twoway}{p_end}
{synoptline}
{p2colreset}{...}

{p 4 4 2}
{it:varlist} is the list of the items: at least three numeric variables, ordinal or binary, each with
at least two categories in the sample. The options below {opt graph} need it.


{marker description}{...}
{title:Description}

{p 4 4 2}
{cmd:itemscreen} looks at a set of items before any factor analysis and lists the pairs that overlap
most, for example because they are worded alike. With {opt graph} it also draws the network the list
comes from. It names pairs to read. It gives no verdict, and it drops nothing.

{p 4 4 2}
It computes the polychoric (tetrachoric) correlations that {helpb dwlsmv} would use, fits a network
of partial correlations to them with a penalty that sets weak links to zero, and gives each pair an
{it:overlap score} between 0 and 1. The score is high when two items are strongly linked and are
linked to the same other items. The table shows it beside the plain correlation, in three levels:

{p2colset 8 30 32 2}{...}
{p2col:High overlap}.30 or more{p_end}
{p2col:Moderate overlap}.25 up to .30{p_end}
{p2col:Some overlap}.20 up to .25{p_end}
{p2colreset}{...}

{p 4 4 2}
The last column says which of the two items is {help itemscreen##tied:more strongly tied to the rest} of the list, or
that they are about equal.

{p 4 4 2}
Pairs below .20 are not listed. They are in {cmd:r(overlap)}.

{p 4 4 2}
This is not exploratory graph analysis (EGA; Golino and Epskamp 2017). EGA also sorts the items into groups and reads a number of
dimensions from them; {cmd:itemscreen} makes no groups and gives no number of dimensions.


{marker options}{...}
{title:Options}

{phang}
{opt graph} draws a circle for each item and a line for each link. A thicker line is a stronger link; its
width goes up in 18 steps of .05 in the size of the link, the widest for .85 and above. The scale is the
same in every graph, so graphs can be compared. Negative links are dashed and in another color. The position
of the items is only layout. The graph carries no text but the labels: for a figure caption, give the
number of observations and the width scale. An item without links is left out of the graph, and a warning
names it. This says nothing against the item. If the graph cannot be drawn, for example because a graph
with the same name exists, the table is shown but no results are stored.

{phang}
{opt labels(string)} replaces the variable names in the graph, in the order of the items. Items that are left
out of the graph need a label too.

{phang}
{opt labsize(#)} sets the size of the labels in points. By default it follows from the number of items and
the longest label.

{phang}
{opt note(string)}, {opt name(string)} and {opt saving(string)} are those of {helpb twoway_options:twoway}.


{marker remarks}{...}
{title:Remarks}

{p 4 4 2}
{bf:What a high score can mean.} Similar wording is one reason. There are three others, and the scores cannot
tell them apart:

{p 8 10 2}
- {it:Two very strong items.} Two items that both measure the factor very well are strongly linked without any
overlap in wording.

{p 8 10 2}
- {it:A short scale.} The fewer items a factor has, the higher the scores of its items. For equally strong items
of one factor the score falls with the length of the scale, whatever the items say.

{p 8 10 2}
- {it:A factor of two items.} Two items that form a factor of their own look exactly like two redundant items of
another factor. Only their content can tell which it is.

{marker levels}{...}
{p 4 4 2}
{bf:What a score of .30 means.} The three levels are labels, not cutoffs. In simulations with six or more items
per factor, scores of .30 or more were rare for pairs that were not built to be redundant, and nearly all
pairs built to correlate .70 reached .30. About four in ten pairs correlating .60 did, and pairs within a group
of three similar items reached it less often. With only three or four items per factor, ordinary pairs
reached .30 more often, and with three very strong items per factor most of them did. Two unusually
strong items can reach it as well. So compare a pair with the rest of the list, and read the items.

{p 4 4 2}
{bf:Short factors.} Items on a factor with only three or four items can be listed simply because the factor is
short. If the factor is well established, being listed is not by itself a reason to drop an item. Read
the items: very high loadings can themselves be a sign of overlapping content.

{p 4 4 2}
{bf:What to do with a listed pair.} Read the two items. A listed pair is a reason to read, not a reason to drop an
item. To see how much a pair matters for a model, fit the model with a covariance between the two
residuals and look at its size, for example
{cmd:dwlsmv (F1 F2 -> y1-y8), efa(F1 F2) cov(e.y1*e.y2)}. {helpb difftest} refuses fits
with {opt efa()}, so it cannot compare the two models.

{marker tied}{...}
{p 4 4 2}
{bf:More strongly tied to the rest.} The last column names the item whose answers the other items on the list
predict better. It describes; it does not advise. In simulations of pairs within one scale, when an item was
named and one of the two gave the more accurate scale, it was almost always that one. Three cautions:

{p 8 10 2}
- If your list covers several scales, the named item may also belong to a second scale. Running one scale at a time
avoids this.

{p 8 10 2}
- If most people endorse one item of the pair but few endorse the other, the column can name the weaker one, because
it favors the item whose answers are distributed like the rest of the list. So compare the two items'
frequencies. In worked examples with two yes/no items of equal strength, the endorsement rates had to be about
30 to 55 percentage points apart with 500 people, and 20 to 50 with 2,000. With five categories scored 1 to 5, the
means had to be about 2 to 2.7 points apart, on opposite sides of the middle.

{p 8 10 2}
- "(about equal)" means that no difference was clear, or that no other items were left to compare with. It does not mean
that the items are interchangeable, and it is common when the sample is not large. With very few observations, fewer
than about 3 for each item on the list, the column says little: a name can then be chance.

{p 4 4 2}
Pairs of items from different scales were not tested. Keeping the named item improves the scale only a little, so
wording and content should decide.

{p 4 4 2}
How it is found: each item of the pair is predicted from all other items, leaving out those at the bound with one of
the two or with an overlap score of .25 or more with one of them. The two multiple correlations, of the answers
as coded and not of the polychoric correlations, are compared as Fisher's z. An item is named when the difference
times the square root of the number of observations is above 1.5. This is not a test.

{p 4 4 2}
{bf:A low score does not always mean no link.} A negative link between two items can cancel what they share with
other items, so a linked pair can have a low score. Such a link shows in the graph and in {cmd:r(links)}.

{marker bound}{...}
{p 4 4 2}
{bf:Pairs at the bound.} When two items nearly always agree, or always disagree, their correlation has no exact
estimate. {cmd:dwlsmv} refuses such a pair, unless its option {opt keepbound} admits it; {cmd:itemscreen} enters it at .999 or -.999, because this is the
strongest overlap there is, and lists it first. Run the screen again without one of the two items: the
pair can hide weaker ones. The smallest penalty is a tenth of the largest correlation, so one correlation near
1 raises the penalty for all items.

{marker repaired}{...}
{p 4 4 2}
{bf:Pairs with an empty cell.} When exactly one cell of the two-by-two table of two binary items is empty, .5 is
added to it and to the cell on its diagonal and taken from the other two, as {cmd:dwlsmv} does. A note names the
pairs.

{p 4 4 2}
{bf:A correlation matrix that is not positive definite.} Correlations estimated pair by pair can contradict each
other, most often with binary items and few observations. The matrix is then replaced by the nearest
positive definite one (Higham 2002) for this screening, never for estimation, and a note gives its smallest eigenvalue before
the change. The table still shows the original correlations.

{p 4 4 2}
{bf:Items without links.} The network can leave an item without any link. Its scores are all 0, and a warning
names it.

{p 4 4 2}
{bf:Sample.} Observations with a missing value on any of the items are left out, as in {cmd:dwlsmv}. Items need
not be reversed first: reversing an item changes the signs of its links and no score.

{marker settings}{...}
{p 4 4 2}
{bf:Settings.} They are fixed. The network is a graphical lasso (Friedman, Hastie, and Tibshirani 2008) without a
penalty on the diagonal, at 100 penalties from the largest absolute correlation down to a tenth of it, equally
spaced in the logarithm. The one with the smallest extended BIC (Foygel and Drton 2010) is taken, with gamma
= .5; if an item then has no link, gamma is .25, and then 0. The links are partial correlations after
shrinkage. The overlap score is the weighted topological overlap (Zhang and Horvath 2005) of the links, with the
absolute value taken at the end. The line under the table gives the penalty that was chosen.

{marker uva}{...}
{p 4 4 2}
{bf:Compared with UVA() in EGAnet.} Unique variable analysis (Christensen, Garrido, and Golino 2023) is the
model for this command. In EGAnet 2.5.0 the smoothing, the penalties, the extended BIC and the
score are the same. What differs:

{p 8 10 2}- the names of the levels;{p_end}
{p 8 10 2}- {cmd:itemscreen} suggests no item to drop, and its last column is not {cmd:UVA()}'s rule: for a pair on its
own {cmd:UVA()} keeps the item that overlaps less with the others, which is a different aim;{p_end}
{p 8 10 2}- missing values are deleted listwise;{p_end}
{p 8 10 2}- the correlations are polychoric at any number of categories, whereas EGAnet by default treats an item with
more than seven categories as continuous;{p_end}
{p 8 10 2}- the .5 for one empty cell of a binary pair, and pairs at the bound, as described above.{p_end}


{marker examples}{...}
{title:Examples}

{marker anxiety}{...}
{p 4 4 2}
{bf:Screening items before choosing the number of factors.} Made-up answers to 16 anxiety items; the wording is
in the variable labels.

{phang2}{stata "use dwlsmv_example_anxiety, clear":. use dwlsmv_example_anxiety, clear}{p_end}
{phang2}{stata "codebook, compact":. codebook, compact}{p_end}
{phang2}{stata "itemscreen worry1-tense8, graph":. itemscreen worry1-tense8, graph}{p_end}
{phang2}{stata "efacompare worry1-tense8, maxfactors(4) graph(2 4)":. efacompare worry1-tense8, maxfactors(4) graph(2 4)}{p_end}

{p 4 4 2}
With four factors, each listed pair forms a factor of its own. Without one item of each pair, two factors are
enough:

{phang2}{stata "efacompare worry1-worry4 worry6-tense5 tense7 tense8, maxfactors(3) graph(2)":. efacompare worry1-worry4 worry6-tense5 tense7 tense8, maxfactors(3) graph(2)}{p_end}

{p 4 4 2}
A listed pair is a reason to read the items, not a rule for dropping one.

{p 4 4 2}
The example data have six three-category items, {cmd:y1}-{cmd:y6}, and 5,000 observations
({cmd:dwlsmv_example.dta}, simulated from two correlated factors of three items each, with nothing redundant):

{phang2}{cmd:. use dwlsmv_example, clear}{p_end}
{phang2}{cmd:. itemscreen y1-y6}{p_end}

{p 4 4 2}
Pairs are listed all the same: with three items per factor this is what a clean scale looks like. The
same with the network, and with labels of your own:

{phang2}{cmd:. itemscreen y1-y6, graph}{p_end}
{phang2}{cmd:. itemscreen y1-y6, graph labels(calm "at ease" rested tense worried restless)}{p_end}

{p 4 4 2}
A near copy of an item, built by hand:

{phang2}{cmd:. set seed 1}{p_end}
{phang2}{cmd:. generate y1copy = cond(runiform() < .8, y1, y2)}{p_end}
{phang2}{cmd:. itemscreen y1-y6 y1copy}{p_end}

{p 4 4 2}
All scores, and the links behind them:

{phang2}{cmd:. matrix list r(overlap), format(%5.3f)}{p_end}
{phang2}{cmd:. matrix list r(links), format(%5.3f)}{p_end}

{marker r}{...}
{p 4 4 2}
The same network in R. Export the correlations (this replaces the data in memory and writes {cmd:R.csv}); if the
matrix was smoothed, use {cmd:r(R_smooth)}:

{phang2}{cmd:. itemscreen y1-y6}{p_end}
{phang2}{cmd:. matrix R = r(R)}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. svmat double R, names(col)}{p_end}
{phang2}{cmd:. format _all %21.17g}{p_end}
{phang2}{cmd:. export delimited using R.csv, datafmt}{p_end}

{p 4 4 2}
and in R, with {cmd:n} set to {cmd:r(N)}:

{phang2}{cmd:R <- as.matrix(read.csv("R.csv")); rownames(R) <- colnames(R)}{p_end}
{phang2}{cmd:EGAnet::network.estimation(R, n = 5000, model = "glasso")}{p_end}
{phang2}{cmd:EGAnet::UVA(R, n = 5000)}{p_end}

{p 4 4 2}
{cmd:network.estimation()} always uses gamma = .5. When {cmd:r(gamma)} is lower, because an item had no link, only
{cmd:UVA()} gives the same network.


{marker results}{...}
{title:Stored results}

{p 4 4 2}
{cmd:itemscreen} stores the following in {cmd:r()}:

{synoptset 18 tabbed}{...}
{p2col 5 18 22 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations{p_end}
{synopt:{cmd:r(p)}}number of items{p_end}
{synopt:{cmd:r(N_missing)}}observations left out because of missing values{p_end}
{synopt:{cmd:r(n_high)}, {cmd:r(n_moderate)}, {cmd:r(n_some)}}number of pairs in each level{p_end}
{synopt:{cmd:r(n_bound)}}number of pairs at the bound; they count in no level{p_end}
{synopt:{cmd:r(lambda)}}the chosen penalty{p_end}
{synopt:{cmd:r(level)}}its number, 1 (the largest) to 100{p_end}
{synopt:{cmd:r(gamma)}}gamma of the extended BIC, .5, .25 or 0{p_end}
{synopt:{cmd:r(ebic)}}extended BIC of the chosen network{p_end}
{synopt:{cmd:r(delta)}}accuracy of the network: every link is within 2d/(1 - d) of the exact solution{p_end}
{synopt:{cmd:r(eigmin)}}smallest eigenvalue of {cmd:r(R)}{p_end}
{synopt:{cmd:r(smoothed)}}1 if the matrix was smoothed, else 0{p_end}
{synopt:{cmd:r(smooth_steps)}}number of smoothing steps; 0 if not smoothed{p_end}

{p2col 5 18 22 2: Macros}{p_end}
{synopt:{cmd:r(items)}}the items{p_end}
{synopt:{cmd:r(unlinked)}}items without links{p_end}

{p2col 5 18 22 2: Matrices}{p_end}
{synopt:{cmd:r(R)}}polychoric (tetrachoric) correlations{p_end}
{synopt:{cmd:r(Rstatus)}}for each pair: 0 ordinary, 1 one empty cell repaired, 2 at the bound{p_end}
{synopt:{cmd:r(R_smooth)}}the smoothed matrix; only if smoothing was needed{p_end}
{synopt:{cmd:r(links)}}the links of the network: partial correlations after shrinkage{p_end}
{synopt:{cmd:r(overlap)}}the overlap scores{p_end}
{synopt:{cmd:r(pairs)}}the listed pairs in the order shown, columns {cmd:item1 item2 overlap corr level bound tied}:
the numbers of the two items, the score, the correlation, the level (3 high, 2 moderate, 1 some, 0 below
.20), whether the pair is at the bound, and the number of the item more strongly tied to the rest, 0 for
about equal; only if a pair is listed{p_end}

{p 4 4 2}
If every correlation is 0, no network is fitted, and {cmd:r(lambda)}, {cmd:r(level)}, {cmd:r(gamma)},
{cmd:r(ebic)} and {cmd:r(delta)} are missing. {cmd:e()} is left as it was. The same data give the same
graph on one computer with the same number of processors. On another computer or Stata version the scores and links agree, but the
positions of the items may differ.


{marker references}{...}
{title:References}

{p 4 8 2}
Christensen, A. P., L. E. Garrido, and H. Golino. 2023. Unique variable analysis: A network psychometrics
method to detect local dependence. {it:Multivariate Behavioral Research} 58: 1165{c -}1182.
{p_end}

{p 4 8 2}
Foygel, R., and M. Drton. 2010. Extended Bayesian information criteria for Gaussian graphical models.
{it:Advances in Neural Information Processing Systems} 23: 604{c -}612.
{p_end}

{p 4 8 2}
Friedman, J., T. Hastie, and R. Tibshirani. 2008. Sparse inverse covariance estimation with the graphical
lasso. {it:Biostatistics} 9: 432{c -}441.
{p_end}

{p 4 8 2}
Golino, H. F., and S. Epskamp. 2017. Exploratory graph analysis: A new approach for
estimating the number of dimensions in psychological research. {it:PLOS ONE} 12(6): e0174035.
{browse "https://doi.org/10.1371/journal.pone.0174035"}.
{p_end}

{p 4 8 2}
Higham, N. J. 2002. Computing the nearest correlation matrix{c -}a problem from finance.
{it:IMA Journal of Numerical Analysis} 22: 329{c -}343.
{p_end}

{p 4 8 2}
Zhang, B., and S. Horvath. 2005. A general framework for weighted gene co-expression network analysis.
{it:Statistical Applications in Genetics and Molecular Biology} 4: article 17.
{p_end}


{marker author}{...}
{title:Author}

{p 4 4 2}
Erik Ruzek{break}
ORCID: {browse "https://orcid.org/0000-0002-0931-1951"}{break}
Source and issues: {browse "https://github.com/bbachilles/dwlsmv"}
{p_end}


{marker acknowledgments}{...}
{title:Acknowledgments}

{p 4 4 2}
Development of {cmd:dwlsmv} was assisted by Claude Code (Anthropic), predominantly
using Claude Opus models. The author reviewed and tested all code and is responsible
for any errors.
{p_end}


{marker alsosee}{...}
{title:Also see}

{p 4 13 2}
Help:  {helpb dwlsmv}, {helpb efacompare}, {helpb difftest}
{p_end}
