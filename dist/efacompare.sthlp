{smcl}
{* Every Stata example in this file run 2027-01-01 at commit c056303c (0.11.0), source build, StataMP 18, linesize 80, on}{...}
{* build/dwlsmv_example.dta: rc 0 throughout, the screeplot and graph() examples included. The Scree plot remark was checked}{...}
{* 2026-11-21 on StataMP 18 (r(301) and the stale e(Ev) as stated). The EGAnet statement (a matrix that is not}{...}
{* positive definite is used as it is) was checked 2026-12-30 with EGAnet 2.4.1 (CRAN) and 2.5.0 (GitHub, bce5f9a2), R 4.6.0; the R lines}{...}
{* ran 2026-12-30 with both. Recheck them at each release.}{...}
{* *! version 0.11.0  30dec2026}{...}
{vieweralsosee "dwlsmv" "help dwlsmv"}{...}
{vieweralsosee "itemscreen" "help itemscreen"}{...}
{vieweralsosee "[MV] screeplot" "help screeplot"}{...}
{viewerjumpto "Syntax" "efacompare##syntax"}{...}
{viewerjumpto "Description" "efacompare##description"}{...}
{viewerjumpto "Options" "efacompare##options"}{...}
{viewerjumpto "Remarks" "efacompare##remarks"}{...}
{viewerjumpto "Examples" "efacompare##examples"}{...}
{viewerjumpto "Stored results" "efacompare##results"}{...}
{viewerjumpto "References" "efacompare##references"}{...}
{viewerjumpto "Author" "efacompare##author"}{...}
{viewerjumpto "Acknowledgments" "efacompare##acknowledgments"}{...}
{viewerjumpto "Also see" "efacompare##alsosee"}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col:{cmd:efacompare} {hline 2}}Fit and over-extraction diagnostics by number of factors{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:efacompare} {varlist} {ifin}
[{cmd:,} {it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt max:factors(#)}}largest number of factors to fit; the default is the largest
with at least one degree of freedom{p_end}
{synopt:{opt eps:ilon(#)}}geomin epsilon, the same for every number of factors{p_end}
{synopt:{opt rst:arts(#)}}number of geomin starts{p_end}
{synopt:{opt keep:bound}}as for {helpb dwlsmv}{p_end}

{syntab:Graph}
{synopt:{opth gr:aph(numlist)}}draw the network of the items, colored by the EFA solution with each of these
numbers of factors; this is not EGA{p_end}
{synopt:{opt cut:off(#)}}smallest loading, in absolute value, that gives an item a factor's color;
default is {cmd:cutoff(.3)}{p_end}
{synopt:{opt label:s(string)}}labels for the items in the graph, one word or quoted phrase per item{p_end}
{synopt:{opt labs:ize(#)}}size of the labels in points{p_end}
{synopt:{opt note(string)}}your own text under the graph{p_end}
{synopt:{opt name(name)}, {opt saving(filename)}}as for {helpb twoway}, with {cmd:replace} if wanted{p_end}
{synoptline}
{p2colreset}{...}

{p 4 4 2}
{it:varlist} is the list of the indicators: at least four numeric variables, which must not be
named {cmd:F1}, {cmd:F2}, and so on (those are the names {cmd:efacompare} gives its factors).


{marker description}{...}
{title:Description}

{p 4 4 2}
{cmd:efacompare} fits the exploratory model of {cmd:dwlsmv}'s {opt efa()} (oblique geomin) with
one factor, two factors, and so on, and shows one row per number of factors, m. Each row is
the result of the standalone command

{phang2}{cmd:. dwlsmv (F1 F2 -> }{it:varlist}{cmd:), efa(F1 F2)}{p_end}

{p 4 4 2}
for that m, on the same sample, and reads its stored results. The command reports the fit,
diagnostics from the rotated solution that bear on whether m is too large, and the largest
residuals of each fit. It gives no
verdict and applies no cutoff: it does not name a number of factors, and it marks no row as best.

{p 4 4 2}
{bf:Columns, first block.}

{p2colset 8 20 22 2}{...}
{p2col:{cmd:m}}the number of factors{p_end}
{p2col:{cmd:df}}degrees of freedom, {it:p}({it:p} - 1)/2 - ({it:p}m - m(m - 1)/2) for {it:p} items;
the thresholds are saturated{p_end}
{p2col:{cmd:status}}{cmd:fitted}: the fit converged. {cmd:not conv}: the unrotated fit did not
converge. {cmd:rot fail}: the geomin rotation did not converge from any start.
{cmd:no start}: no usable starting values for the loadings, so nothing was fitted{p_end}
{p2col:{cmd:T3}, {cmd:p}}the scaled-and-shifted test statistic and its p-value, {cmd:e(T3)} and
{cmd:e(p_T3)}{p_end}
{p2col:{cmd:RMSEA}, {cmd:CFI}, {cmd:TLI}}the scaled fit indices, {cmd:e(rmsea_s)}, {cmd:e(cfi_s)},
{cmd:e(tli_s)}{p_end}
{p2col:{cmd:SRMR}}the standardized root mean square residual, {cmd:e(srmr)}; see
{help efacompare##residuals:Residuals}{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:Columns, second block.}

{p2colset 8 20 22 2}{...}
{p2col:{cmd:m}}the number of factors{p_end}
{p2col:{cmd:minima}}the number of distinct minima of the geomin criterion that the starts
reached, column {cmd:minima} of {cmd:dwlsmv}'s {cmd:e(rot)}{p_end}
{p2col:{cmd:gap}}the difference in the criterion between the best and the second-best distinct
minimum, column {cmd:gap} of {cmd:e(rot)}; missing when only one minimum was found, and at m = 1{p_end}
{p2col:{cmd:lam3}}for each factor, the third-largest absolute value among its loadings; the
smallest of these over the factors. A factor defined by fewer than three loadings gives
a small value{p_end}
{p2col:{cmd:phimax}}the largest absolute off-diagonal element of the factor correlation matrix
{cmd:e(Phi_b1)}; missing at m = 1{p_end}
{p2col:{cmd:comm1}}1 if the unrotated fit is inadmissible because an indicator's communality
exceeds 1 (column {cmd:nose} of {cmd:e(rot)} is 2), 0 otherwise{p_end}
{p2col:{cmd:ev_m}}the m-th eigenvalue of the sample polychoric (tetrachoric) correlation matrix,
from {cmd:e(Ev)}; the same eigenvalues {helpb screeplot} plots{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:Third block: largest residuals.} For each fitted m, the three pairs of items with the
largest absolute normalized residual, largest first; ties keep the order of the items.

{p2colset 8 20 22 2}{...}
{p2col:{cmd:m}, {cmd:rank}}the number of factors, and the pair's rank within that m{p_end}
{p2col:{cmd:pair}}the two items, each name abbreviated to 10 characters{p_end}
{p2col:{cmd:residual}}the sample polychoric (tetrachoric) correlation minus the correlation the
model implies, signed: positive when the sample correlation is larger than the implied one; from
{cmd:e(Resid)}{p_end}
{p2col:{cmd:norm.res.}}the residual divided by the estimated standard error of the sample
correlation; from {cmd:e(Nresid)}{p_end}
{p2colreset}{...}

{p 4 4 2}
A value that does not exist for a row is shown as {cmd:.}.

{p 4 4 2}
{cmd:efacompare} gives no difference test between m and m + 1 (a design decision; {helpb difftest}
refuses EFA results). Parallel analysis is not provided. The eigenvalue column is descriptive,
as is {helpb screeplot}.


{marker options}{...}
{title:Options}

{phang}
{opt maxfactors(#)} sets the largest number of factors fitted; the table has rows for
m = 1, ..., {it:#}. By default the table ends at the largest m that leaves at least one degree of
freedom. {opt maxfactors()} may reach the one m with df = 0, which is shown with a note. A
larger value is refused (rc 198), and the message names the largest m allowed.
Fewer than four items are refused: with three, one factor already has no degrees of freedom.

{phang}
{opt epsilon(#)} and {opt rstarts(#)} are passed to every fit and mean what they mean in
{helpb dwlsmv}. Without them each row uses what the standalone fit would use, which includes
a geomin epsilon that depends on m; see {help efacompare##remarks:Remarks}.

{phang}
{opt keepbound} is passed to every fit; see {helpb dwlsmv}.

{phang}
{opt graph(numlist)} draws one panel for each number of factors listed, for example {cmd:graph(2 3)}, side by
side and with the items in the same places. You name the numbers; none is chosen for you. The largest may not be
above the largest m fitted. If only one is drawn, the graph without colors stands beside it. {bf:The colors are}
{bf:the factors of the EFA, not clusters found in the network:} this is not exploratory graph analysis (EGA). See
{help efacompare##graph:The colored graph}. The options below need {opt graph()}.

{phang}
{opt cutoff(#)} is the loading, in absolute value, from which an item gets a factor's color. It must be above 0
and below 1; the default is .30. It affects the graph only.

{phang}
{opt labels(string)} replaces the variable names in the graph, in the order of the items. Items that are left out
of the graph need a label too.

{phang}
{opt labsize(#)} sets the size of the labels in points. By default it depends on the number of items and panels and
on the length of the labels.

{phang}
{opt note(string)}, {opt name(name)}, and {opt saving(filename)} are those of {helpb twoway}. A name or file that
exists is refused before anything is fitted, unless you add {cmd:replace}. If the graph cannot be drawn or saved for another
reason, a message says so and the table and stored results are kept.

{p 4 4 2}
{cmd:group()}, {cmd:invariance()}, {cmd:metric()}, {cmd:standardized}, and the options for
standard errors, intervals and thresholds are not options of {cmd:efacompare}: they belong to one
fit, are not available with {cmd:efa()}, or, like {cmd:metric()}, apply only to factors outside the
block, which an exploratory factor analysis does not have. Using one gives Stata's error 198.


{marker remarks}{...}
{title:Remarks}

{p 4 4 2}
{bf:The geomin epsilon changes with m.} Unless you give {opt epsilon()}, the rotation uses 1e-4
at m = 2, 1e-3 at m = 3 and 1e-2 at m of 4 or more (m = 1 has no rotation). The rotated columns
({cmd:minima}, {cmd:gap}, {cmd:lam3}, {cmd:phimax}) are then not computed on one footing across
rows. The table says so. With {opt epsilon()} one value is used for every m.

{p 4 4 2}
{bf:The rotated diagnostics are conditional on the selected minimum.} Geomin can have several
local minima. Each row's {cmd:lam3} and {cmd:phimax} describe the minimum that the fit
selected, the one with the smallest criterion among the starts that converged. {cmd:minima} and
{cmd:gap} say whether other minima were found.

{p 4 4 2}
{bf:Signs that m may be too large.} A small {cmd:lam3}, several {cmd:minima}, {cmd:comm1} equal
to 1, or a row that did not converge or whose rotation failed can accompany an m that is too
large. None is a test of it, and none comes with a cutoff. In simulated data with 8 or 12 ordinal
or binary items, each of these also occurred at the correct m, most often when a factor had few
items or two factors were correlated .9. The reverse does not hold either: a row that is fitted
without trouble is not evidence that its m is right. With clear factors of six items and N of 500
or 2000, about two thirds or more of the fits with one factor too many converged and rotated. These
simulations used the starting values of earlier versions, not those of 0.10.0. A
large {cmd:phimax} is not such a sign by itself, because real factors can be strongly correlated.

{p 4 4 2}
{bf:Misfit does not say what is missing.} In the same simulated data, when the factors were clear
(four or six items each, correlations of .7 or less), three things separated a real m-th factor from
a spurious one well: the misfit in the row for m - 1, the improvement in RMSEA, CFI and TLI from that
row to the next, and {cmd:lam3} and {cmd:ev_m} in the row for m. Misfit was misleading when it had
another source. Many weak influences shared among the items (minor factors) left more misfit in the
one-factor row than a real group of three items did, and more than two factors correlated .9 did; a
larger sample made this worse. So a poor SRMR, RMSEA or {cmd:p} in one row does not show that the
next factor is a substantive one. Look at which items load on the added factor and whether it makes
sense, and at the largest residuals: a single pair that stands out can reflect something
those two items share, such as similar wording, instead of a factor.

{p 4 4 2}
{bf:Conventional cutoffs were not calibrated for WLSMV EFA.} The usual RMSEA and CFI thresholds
have not been established for this estimator and these models, and {cmd:dwlsmv} has not checked
them. Do not read them as validated for these columns.

{marker residuals}{...}
{p 4 4 2}
{bf:Residuals: SRMR and the largest residuals answer different questions.} A residual is the
sample polychoric (tetrachoric) correlation of a pair minus the correlation the model implies.
SRMR summarizes all of them in one number, in correlation units: the square root of (the sum of
the squared residuals over the {it:p}({it:p} - 1)/2 pairs, divided by {it:p}({it:p} + 1)/2),
as lavaan computes {cmd:srmr} for categorical indicators. The thresholds do not enter. The
largest-residuals block shows where the most conspicuous discrepancies are, each relative to its
own sampling precision. The two can disagree: a small SRMR can come with one pair the model
reproduces badly, and a pair whose correlation is estimated precisely can have a large normalized
residual and a small residual. SRMR need not fall as m rises, because the fit minimizes a weighted
discrepancy, not the sum of squares SRMR uses.

{p 4 4 2}
{bf:The normalized residual is descriptive, not a test.} It is the residual divided by
sqrt(gamma_kk/N), where gamma_kk is the estimated asymptotic variance of the pair's sample
correlation: the asymptotic standard error of the sample correlation, not of the residual. So
even in large samples it is not standard normal when the model is correct. It serves to rank the
eligible pairs within one row. It is not a formal z-test: no critical value applies to it, 1.96
included, and the table marks none. In sparse data and small samples that standard error can
itself be poorly estimated, for ordinary pairs as well as the ones footnoted.

{p 4 4 2}
{bf:Pairs not ranked.} A pair whose two-way table had one empty cell repaired, or whose
correlation is held at the bound under {opt keepbound}, has no normalized residual (it is
missing in {cmd:e(Nresid)}). It is left out of the ranking and named in a footnote. Its residual
still counts in SRMR and is in {cmd:e(Resid)}. Which pairs these are depends on the data only,
so they are the same in every row.

{p 4 4 2}
{bf:Rows left out, and rows with df = 0.} A row that did not converge, whose rotation failed, or
that had no usable starting values has no residuals and is left out of the block, with a footnote. A fitted row with df = 0 is kept.
There the model has as many parameters as there are correlations, and T3 and the fit indices are
not available. Residuals near zero mean the model reproduces the correlations exactly; larger
ones mean the model does not reproduce them, as happens when no exact solution exists, which T3
and the fit indices cannot show. No cutoff separates the two, and a footnote says so.

{marker graph}{...}
{p 4 4 2}
{bf:The colored graph.} It puts two things in one picture. The lines are links between items, from a network: the same
one that {helpb itemscreen} draws for the same items and sample, in the same places. Its help says how the network is
computed and how to read a line. The colors are the factors on which each item loads in the EFA. The graph shows which
links lie behind a factor solution, for example two items worded alike that form a factor of their own.

{p 4 4 2}
{bf:This is not exploratory graph analysis (EGA).} In EGA the colors are clusters found in the network; here no
clusters are computed, so the graph does not show whether EFA and EGA agree. Colors that fit the links are not independent
support for the factors, since both start from the same correlations. The network does not depend on the number of factors,
so only the colors change from panel to panel. {bf:The graph does not choose the number of factors,}
and no panel is marked as best.

{p 4 4 2}
An item has the color and letter of each factor on which its loading is at least {opt cutoff()} in absolute
value. With two or more such factors its circle is divided in proportion to the absolute loadings on them: with
loadings of .7 and .3, 70% of the circle has the color of the first factor and 30% that of the second. {bf:The split shows the balance}
{bf:between factors, not how large the loadings are:} .6 and .6 look the same as .4 and .4. Loadings below the cutoff have no part
in it, so with .7 and .29 the whole circle has one color. {bf:The graph does not show the sign of a loading:} .7 and -.3 look the
same as .7 and .3. To see the signs after {cmd:graph(2)}, type {cmd:matrix list r(loadings_2)}; {cmd:dwlsmv} with {opt efa()} shows
the same loadings in its table. An item below the cutoff on every
factor is gray and has no letter. An item near the cutoff can change color with little change in its
loading, so look at the loadings too: they are in {cmd:r(loadings_2)}, {cmd:r(loadings_3)}, and so on. They are the rotated
(pattern) loadings of the standalone fit, and the colors are conditional on the selected minimum of geomin, as
above. There are eight colors; from a ninth factor on they repeat, and the letters tell the factors apart.

{p 4 4 2}
A letter follows a factor from panel to panel. {cmd:dwlsmv} numbers the factors anew at each m, so
its {cmd:F1} with two factors need not resemble its {cmd:F1} with three. The factors of each panel are therefore
matched to those of the panel before by the congruence of their loadings (Tucker's coefficient, sign ignored), the most similar
two first; a factor left over gets the next letter. The output lists which factor each letter is. A shared letter
means the closest match, not that the two factors are the same.

{p 4 4 2}
An item without links is left out of every panel, and a warning names it. A number of factors whose
fit or rotation failed has no panel, and the output says why. The graph has no text but the labels, the letters
and a title over each panel, such as "EFA: 2 factors".

{marker correlations}{...}
{p 4 4 2}
{bf:The correlations.} {cmd:r(R)} holds the polychoric correlations the fits are based on, and
{cmd:r(Rstatus)} marks pairs that were repaired (1) or held at the bound (2). Both depend on the
data only, so they are the same for every m; they are not returned if no row converged, not even
m = 1, although {cmd:r(Ev)} can be. They can be used in other software, for example for
exploratory graph analysis (EGA; Golino and Epskamp 2017) with the R package EGAnet; see the
{help efacompare##ega:last example}. EGA is a different method with its own settings, and
{cmd:dwlsmv} has not evaluated it. Agreement with {cmd:efacompare} is not independent evidence,
since both use the same correlations. If the matrix is not positive definite, which can happen
with pairs at the bound, EGAnet uses it as it is.

{p 4 4 2}
{bf:Rows that did not converge.} If the unrotated fit at an m does not converge, the row shows
m, df and {cmd:status} {cmd:not conv} and nothing else. {cmd:dwlsmv} posts the last iterate of such
a fit, but a last iterate is not a solution, so no fit statistic or rotated diagnostic is read from
it. If the geomin rotation does not converge from any start, {cmd:dwlsmv} posts nothing, and the row
shows m, df and {cmd:status} {cmd:rot fail}. If no usable starting values can be computed for the
loadings, nothing is fitted, and the row shows m, df and {cmd:status} {cmd:no start}, which can happen
at m = 1 too. It concerns the starting values, not whether the model is identified, and can happen when
an item, or every item, is uncorrelated with the others; see
{help dwlsmv##efastart:Starting values with efa()}. The command goes on to the next m after any of the three. Any
other failure of {cmd:dwlsmv} at an m stops {cmd:efacompare} with that return code, and the
message gives the {cmd:dwlsmv} command to run to see the failure itself.

{p 4 4 2}
{bf:Time.} A row for an m that is too large for the data can take far longer than the others,
because the fit runs to its iteration limit before it is declared not converged. The command prints
one dot per m as it goes.

{p 4 4 2}
{bf:Results left behind.} {cmd:efacompare} leaves your estimation results as they were:
nothing is left in {cmd:e()}.

{p 4 4 2}
{bf:Scree plot.} Typed without an argument, {helpb screeplot} reads {cmd:e(Ev)}, so after
{cmd:efacompare} it either stops with r(301) or, if an earlier {cmd:dwlsmv} EFA fit is still in
{cmd:e()}, plots that fit's eigenvalues, which can come from other items or another sample. Plot
{cmd:r(Ev)} instead, as in the {help efacompare##scree:example} below.


{marker examples}{...}
{title:Examples}

{p 4 4 2}
The example data have six three-category indicators, {cmd:y1}-{cmd:y6}, and 5,000 observations
({cmd:dwlsmv_example.dta}, simulated from two correlated factors):

{phang2}{cmd:. use dwlsmv_example, clear}{p_end}
{phang2}{cmd:. efacompare y1-y6}{p_end}

{p 4 4 2}
One epsilon for every m, and a subsample:

{phang2}{cmd:. efacompare y1-y6 if y1 > 0, epsilon(1e-3)}{p_end}

{p 4 4 2}
With six items, m = 3 leaves df = 0; {opt maxfactors()} reaches it. On these data the unrotated
fit at m = 3 does not converge, as {cmd:dwlsmv} itself reports for that model, so the m = 3 row is
blank and footnoted:

{phang2}{cmd:. efacompare y1-y6, maxfactors(3)}{p_end}

{p 4 4 2}
The table as a matrix, and the eigenvalues:

{phang2}{cmd:. return list}{p_end}
{phang2}{cmd:. matrix list r(table)}{p_end}

{p 4 4 2}
The network of the items, colored by the solution with two factors:

{phang2}{cmd:. efacompare y1-y6, graph(2)}{p_end}

{p 4 4 2}
One and two factors side by side, with a higher cutoff:

{phang2}{cmd:. efacompare y1-y6, graph(1 2) cutoff(.4)}{p_end}

{marker scree}{...}
{p 4 4 2}
A scree plot of the eigenvalues, from {cmd:r(Ev)}:

{phang2}{cmd:. matrix ev = r(Ev)}{p_end}
{phang2}{cmd:. screeplot ev}{p_end}

{marker ega}{...}
{p 4 4 2}
The correlations, exported for other software (this replaces the data in memory and writes
{cmd:R.csv} in the working directory):

{phang2}{cmd:. efacompare y1-y6}{p_end}
{phang2}{cmd:. matrix R = r(R)}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. svmat double R, names(col)}{p_end}
{phang2}{cmd:. format _all %21.17g}{p_end}
{phang2}{cmd:. export delimited using R.csv, datafmt}{p_end}

{p 4 4 2}
and in R, with {cmd:n} set to {cmd:r(N)}:

{phang2}{cmd:R <- as.matrix(read.csv("R.csv")); rownames(R) <- colnames(R)}{p_end}
{phang2}{cmd:EGAnet::EGA(R, n = 5000)}{p_end}


{marker results}{...}
{title:Stored results}

{p 4 4 2}
{cmd:efacompare} stores the following in {cmd:r()}:

{synoptset 18 tabbed}{...}
{p2col 5 18 22 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations{p_end}
{synopt:{cmd:r(p)}}number of items{p_end}
{synopt:{cmd:r(maxfactors)}}largest number of factors shown{p_end}

{p2col 5 18 22 2: Matrices}{p_end}
{synopt:{cmd:r(table)}}one row per m (row names {cmd:m1}, {cmd:m2}, ...), columns
{cmd:m df status conv T3 p RMSEA CFI TLI minima gap lam3 phimax comm1 ev_m srmr}; {cmd:status} is 1 (fitted),
2 (not converged), 3 (rotation failed) or 4 (no usable starting values); {cmd:conv} is 1 or 0, and
missing for 3 and 4. The largest residuals are shown, not stored; they are in the standalone fit's
{cmd:e(Resid)} and {cmd:e(Nresid)}{p_end}
{synopt:{cmd:r(Ev)}}1 x p eigenvalues of the sample correlation matrix, as {cmd:e(Ev)} of any one
of the fits; not returned if every row's {cmd:status} is 3 or 4{p_end}
{synopt:{cmd:r(R)}}p x p polychoric (tetrachoric) correlation matrix of the items; not returned if no
row converged{p_end}
{synopt:{cmd:r(Rstatus)}}p x p, for each pair in {cmd:r(R)}: 0 ordinary, 1 one empty cell repaired,
2 held at the bound ({opt keepbound}); not returned if no row converged{p_end}

{p 4 4 2}
With {opt graph()} it also stores

{p2col 5 18 22 2: Scalars}{p_end}
{synopt:{cmd:r(cutoff)}}the cutoff for a color{p_end}

{p2col 5 18 22 2: Matrices}{p_end}
{synopt:{cmd:r(links)}}p x p, the links of the network, as in {helpb itemscreen}{p_end}
{synopt:{cmd:r(loadings_}{it:m}{cmd:)}}p x m rotated loadings, for each m in {opt graph()} that has a solution{p_end}
{synopt:{cmd:r(letters)}}one row per such m (row names {cmd:m2}, {cmd:m3}, ...), one column per factor: 1 for
letter A, 2 for B, and so on; missing beyond m. Not returned if no m in {opt graph()} has a solution{p_end}
{synopt:{cmd:r(R_smooth)}}the smoothed correlation matrix the network was computed from; only if the matrix
is not positive definite{p_end}


{marker references}{...}
{title:References}

{p 4 8 2}
Asparouhov, T., and B. Muthén. 2010. Simple second order chi-square correction.
Mplus technical note, May 3, 2010.
{browse "https://www.statmodel.com/download/WLSMV_new_chi21.pdf"}.
{p_end}

{p 4 8 2}
Browne, M. W. 2001. An overview of analytic rotation in exploratory factor analysis.
{it:Multivariate Behavioral Research} 36: 111{c -}150.
{p_end}

{p 4 8 2}
Golino, H. F., and S. Epskamp. 2017. Exploratory graph analysis: A new approach for
estimating the number of dimensions in psychological research. {it:PLOS ONE} 12(6): e0174035.
{browse "https://doi.org/10.1371/journal.pone.0174035"}.
{p_end}

{p 4 8 2}
Muthén, B., S. H. C. du Toit, and D. Spisic. 1997. Robust inference using
weighted least squares and quadratic estimating equations in latent variable
modeling with categorical and continuous outcomes. Unpublished manuscript.
{p_end}

{p 4 8 2}
Yates, A. 1987. {it:Multivariate Exploratory Data Analysis: A Perspective on Exploratory}
{it:Factor Analysis}. Albany, NY: State University of New York Press.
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
Help:  {helpb dwlsmv}, {helpb itemscreen}, {helpb screeplot}, {helpb difftest}
{p_end}
