{smcl}
{* Executed under StataMP 18 on 2027-01-01 at commit c056303c (0.11.0) on the source build, data from tools/build_example.do, esttab}{...}
{* installed: the 54 commands that can be clicked here, in order, net get excepted; the model with one block and a factor G of}{...}
{* "Exploratory blocks with other factors" (on dwlsmv_example_so.dta, y1-y9 used); the examples of difftest.sthlp, dwlsmv_estat.sthlp,}{...}
{* efacompare.sthlp and itemscreen.sthlp; efa() with sort; and vce(cluster), with difftest and with 30 clusters of unequal size}{...}
{* (effective number 7.79, "about 8" in "Clustered data"), on cluster ids made up for the run. The random-intercept abort at rc 3498 as}{...}
{* documented, every other command rc 0, every fit posting e(version) 0.11.0, no fit triggering recovery; T3 chi2(8) 5.154, p 0.7410. The}{...}
{* numbers quoted in "Modification indices" reproduce (RS 506.698, EPC 0.2373, refit 0.2342), and so do the .4884 of "Factors with one}{...}
{* indicator" and the T3 of the worked example (chi2(40) 32.525; its Mplus column is fixtures/expected/mplus_esem_mb.csv, case mbp). The}{...}
{* model with G: chi2(20) 25.313; G <- F1 .192, G <- F2 .248. The notes quoted under "Second-order factors" are copied from the source strings; the examples do not}{...}
{* print all of them. The fit-index sentence in "Residual covariances among indicators" rests on tests/unit/test_fitidx_rescov.do. The}{...}
{* memory figures in Description were measured 2026-12-26 (docs/status.md, D16), the simulation figures in "Clustered data" come from}{...}
{* the studies in docs/notes; neither was run again.}{...}
{* *! version 0.11.0  30dec2026}{...}
{vieweralsosee "[SEM] sem" "help sem"}{...}
{vieweralsosee "[R] nlcom" "help nlcom"}{...}
{vieweralsosee "[SEM] gsem" "help gsem"}{...}
{vieweralsosee "difftest" "help difftest"}{...}
{vieweralsosee "efacompare" "help efacompare"}{...}
{vieweralsosee "itemscreen" "help itemscreen"}{...}
{vieweralsosee "estat reliability" "help dwlsmv_estat"}{...}
{viewerjumpto "Syntax" "dwlsmv##syntax"}{...}
{viewerjumpto "Description" "dwlsmv##description"}{...}
{viewerjumpto "Quick start" "dwlsmv##quickstart"}{...}
{viewerjumpto "Options" "dwlsmv##options"}{...}
{viewerjumpto "Output" "dwlsmv##output"}{...}
{viewerjumpto "Fit indices" "dwlsmv##fitindices"}{...}
{viewerjumpto "Residuals" "dwlsmv##residuals"}{...}
{viewerjumpto "Standardized estimates" "dwlsmv##standardized"}{...}
{viewerjumpto "What sem reads and what dwlsmv refuses" "dwlsmv##refusals"}{...}
{viewerjumpto "Not available in this version" "dwlsmv##notavailable"}{...}
{viewerjumpto "The metric" "dwlsmv##metric"}{...}
{viewerjumpto "Recovery of a marker-metric fit" "dwlsmv##recovery"}{...}
{viewerjumpto "Covariates" "dwlsmv##covariates"}{...}
{viewerjumpto "Clustered data" "dwlsmv##cluster"}{...}
{viewerjumpto "Second-order factors" "dwlsmv##secondorder"}{...}
{viewerjumpto "Factors with one indicator" "dwlsmv##oneitem"}{...}
{viewerjumpto "Residual covariances among indicators" "dwlsmv##rescov"}{...}
{viewerjumpto "Modification indices" "dwlsmv##mi"}{...}
{viewerjumpto "Categories and indicator order" "dwlsmv##categories"}{...}
{viewerjumpto "Measurement invariance across groups" "dwlsmv##invariance"}{...}
{viewerjumpto "Exploratory factor analysis" "dwlsmv##efa"}{...}
{viewerjumpto "Exploratory blocks with other factors" "dwlsmv##esem"}{...}
{viewerjumpto "Several blocks" "dwlsmv##esemmb"}{...}
{viewerjumpto "Comparison with lavaan and Mplus" "dwlsmv##comparison"}{...}
{viewerjumpto "Simulation evidence for rotated estimates" "dwlsmv##simulation"}{...}
{viewerjumpto "Examples" "dwlsmv##examples"}{...}
{viewerjumpto "Stored results" "dwlsmv##results"}{...}
{viewerjumpto "Changes in 0.11.0" "dwlsmv##changes011"}{...}
{viewerjumpto "Changes in 0.10.0" "dwlsmv##migration"}{...}
{viewerjumpto "References" "dwlsmv##references"}{...}
{viewerjumpto "Author" "dwlsmv##author"}{...}
{viewerjumpto "Acknowledgments" "dwlsmv##acknowledgments"}{...}
{viewerjumpto "Also see" "dwlsmv##alsosee"}{...}
{p2colset 1 15 17 2}{...}
{p2col:{bf:dwlsmv} {hline 2}}SEM/CFA for ordinal indicators by DWLS with the WLSMV (T3) test{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 15 2}
{cmd:dwlsmv} {it:paths} {ifin}
[{cmd:,} {it:options}]

{p 4 4 2}
{it:paths} are {helpb sem} path specifications, for example
{cmd:(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)}.

{p 4 4 2}
A factor may also be measured only by other factors, a {it:second-order factor},
as in {cmd:(G -> F1 F2 F3)} with each {cmd:F} measured by indicators; see
{help dwlsmv##secondorder:Second-order factors}.

{p 4 4 2}
One observed variable may appear as a {it:covariate}, a binary variable coded 0 and 1; see
{help dwlsmv##covariates:Covariates}.

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{cmdab:met:ric(}{cmdab:mark:er}{cmd:|}{cmdab:unit:variance}{cmd:)}}how factors the user did not
normalise are scaled; default {cmd:metric(marker)}{p_end}
{synopt:{opth gr:oup(varname)}}fit the model in each group defined by
{it:varname}; requires {opt invariance()}{p_end}
{synopt:{opt inv:ariance(level)}}equality across groups: {cmdab:conf:igural},
{cmdab:thr:esholds}, {cmdab:met:ric} or {cmdab:scal:ar}; requires {opt group()} and
{cmd:metric(unitvariance)}; see
{help dwlsmv##invariance:Measurement invariance}{p_end}
{synopt:{cmd:efa(}{it:namelist}[{cmd:,} {it:efa_opts}]{cmd:)}}make these
factors one exploratory block, with oblique geomin rotation; repeat the option
for {help dwlsmv##esemmb:several blocks}. {it:efa_opts} are {opt eps:ilon(#)} and
{cmdab:rot:ation(geomin)}, for that block only{p_end}
{synopt:{opt eps:ilon(#)}}geomin epsilon of every block without its own; default
depends on the number of factors in the block{p_end}
{synopt:{cmdab:rot:ation(geomin)}}the rotation; geomin is the default and the only
one in this version{p_end}
{synopt:{opt rst:arts(#)}}number of rotation starts for each block; default is
{cmd:rstarts(30)}{p_end}
{synopt:{opt se}}with {opt efa()}, display the standard errors of the rotated
loadings and factor correlations{p_end}
{synopt:{opt ci}}with {opt efa()}, display Wald confidence intervals for them{p_end}
{synopt:{opt sort}}with {opt efa()}, display the loadings by size, grouped by
factor{p_end}
{synopt:{opt thr:esholds}}display the thresholds, which are hidden by default
unless {opt invariance()} constrains them{p_end}
{synopt:{opt nothr:esholds}}hide the thresholds{p_end}
{synopt:{opt keep:bound}}keep polychoric pairs at the bound instead of
aborting; see {help dwlsmv##keepbound:keepbound}{p_end}
{synopt:{cmd:vce(}{cmdab:cl:uster} {it:id}[{cmd:,} {cmdab:jack:knife} {cmdab:nojack:knife}]{cmd:)}}standard errors and tests for persons sampled in
clusters; see {help dwlsmv##cluster:Clustered data}{p_end}
{synopt:{opt stand:ardized}}display the standardized solution, with the
residual variances; see {help dwlsmv##standardized:Standardized estimates}{p_end}
{synopt:{opt mind:ices}}display modification indices and store them in {cmd:e(MI)}; see
{help dwlsmv##mi:Modification indices}{p_end}
{synopt:{opt minc:hi2(#)}}with {opt mindices}, show only indices of at least {it:#};
default is {cmd:minchi2(3.841)}, the 5% critical value{p_end}
{synopt:{opt l:evel(#)}}set confidence level; default is {cmd:level(95)}{p_end}
{synopt:{it:sem_options}}options that change how {cmd:sem} reads the model;
see {help dwlsmv##semopts:sem options}{p_end}
{synoptline}

{p 8 15 2}
{cmd:dwlsmv} [{cmd:,} {opt stand:ardized} {opt l:evel(#)} {opt se} {opt ci} {opt sort} {opt thr:esholds} {opt nothr:esholds}
{opt mind:ices} {opt minc:hi2(#)}]

{p 4 6 2}
Typing {cmd:dwlsmv} without a model redisplays the header and coefficient
table of the last {cmd:dwlsmv} fit, standardized if you ask, with the display
options above (the notes block is not redisplayed).{p_end}


{marker description}{...}
{title:Description}

{p 4 4 2}
{cmd:dwlsmv} fits structural equation and confirmatory factor models to ordinal
and binary indicators by diagonally weighted least squares on thresholds and
polychoric correlations, with the scaled-and-shifted (T3) mean- and
variance-adjusted test statistic. The asymptotic covariance matrix of the
sample statistics is estimated empirically.

{p 4 4 2}
{cmd:dwlsmv} also fits exploratory factor analyses (EFA) and exploratory structural
equation models (ESEM). In an ESEM, one or more blocks of factors have freely estimated
loadings on all of their indicators, rotated by oblique geomin, and stand in a model with other
factors, paths, covariances and residual covariances. The rotated estimates have standard errors.
To our knowledge (December 2026), {cmd:dwlsmv} is the first Stata command to fit ESEMs, and it
does so for ordinal and binary indicators.
See {help dwlsmv##efa:Exploratory factor analysis} and
{help dwlsmv##esem:Exploratory blocks with other factors}.

{p 4 4 2}
The model is written in {helpb sem}'s path syntax, and {cmd:sem} itself reads
it: {cmd:dwlsmv} runs {cmd:sem} {it:paths}{cmd:,} {it:sem_options}
{cmd:noestimate} on a dummy dataset that holds only the model's observed
variables (N = 200, generated from one factor), and translates what {cmd:sem}
reports into the model it fits. {cmd:sem} therefore never sees your data, and
its defaults apply exactly as in {cmd:sem}: the first-listed indicator anchors
a factor, exogenous factor covariances are free, varlist shorthand and either
arrow direction work. Your data, sort order, random-number state and active
estimation results are restored afterwards.

{p 4 4 2}
Estimation uses the observations selected by {ifin} with no missing value on
any indicator (listwise deletion). It has two stages. The {it:first stage}
estimates the thresholds of each indicator and then the polychoric correlation of
each pair of indicators; the model plays no part in it. The second stage fits the
model to those estimates, starting from an unweighted least squares (ULS) fit.

{p 4 4 2}
{bf:Memory.} The memory a fit needs depends mainly on the number of thresholds and correlations,
because {cmd:dwlsmv} holds their full covariance matrix, and it grows with about the fourth power of the
number of indicators. In single-group fits with five categories per indicator, the most memory
Stata used was about 0.13 GB with 40 indicators, 0.3 GB with 60 and 1.6 GB with 100
(Stata/MP 18 on Windows). With 100 indicators it was about the same for 1,000 and for 5,000
observations. For 200 indicators the same growth implies about 25 GB; that was not measured.

{marker quickstart}{...}
{p 4 4 2}
{bf:Quick start.} With the example data in the working directory (see
{help dwlsmv##examples:Examples} for how to get them), fit a model with two
correlated factors, then display its standardized solution:

{phang2}{stata "use dwlsmv_example.dta, clear":. use dwlsmv_example.dta, clear}{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6)}{p_end}
{phang2}{stata "dwlsmv, standardized":. dwlsmv, standardized}{p_end}

{p 4 4 2}
What is displayed is described under {help dwlsmv##output:Output}. If the output says that
the fit did not converge, see {help dwlsmv##unconverged:A fit that does not converge}.


{marker options}{...}
{title:Options}

{phang}
{cmdab:met:ric(}{cmdab:mark:er}{cmd:|}{cmdab:unit:variance}{cmd:)} chooses how a factor is scaled when you did
not scale it yourself. {cmd:marker}, the default, is {cmd:sem}'s own
normalisation: the first-listed indicator's loading is fixed at 1.
{cmd:unitvariance} fixes the factor's variance at 1 for an exogenous factor
and its {it:disturbance} variance at 1 for an endogenous factor. It never
overrides a constraint you wrote. A marker-metric fit that runs into trouble is
refitted from a unit-variance solution (see
{help dwlsmv##recovery:Recovery of a marker-metric fit}). See also
{help dwlsmv##metric:The metric} and, for a model with a random intercept,
{help dwlsmv##unanchored:A factor that sem leaves unanchored}.
The option and its value can be shortened to the underlined letters:
{cmd:met(unit)} is {cmd:metric(unitvariance)}. The output and {cmd:e(metric)}
show the full name. The other options underlined in the table above can be
shortened in the same way, and so can the levels of {opt invariance()}.

{phang}
{opth group(varname)} names the variable whose values define the groups. Its
values must be nonnegative integers; for a string variable, create one with
{cmd:egen newgrp = group(}{it:varname}{cmd:)} or {helpb encode}. Observations
with a missing value of {it:varname} are excluded. Groups are ordered by value,
and the lowest value is the first, or reference, group. At least two groups
must remain in the estimation sample. In this version {opt group()} is
available only together with {opt invariance()}.

{phang}
{opt invariance(level)} fits the model at one level of measurement invariance
across the groups: {cmd:configural} (the same model in every group, nothing
constrained equal), {cmd:thresholds} (thresholds equal), {cmd:metric}
(thresholds and loadings equal) or {cmd:scalar} (thresholds and loadings
equal, factor means estimated in the groups after the first). It requires
{cmd:metric(unitvariance)}. Each command fits one level. These levels are not
{cmd:sem}'s {cmd:ginvariant()} classes, and {cmd:ginvariant()} is not
available. See {help dwlsmv##invariance:Measurement invariance}.

{phang}
{cmd:efa(}{it:namelist}[{cmd:, epsilon(}{it:#}{cmd:)} {cmd:rotation(geomin)}]{cmd:)}
marks the factors in {it:namelist} as one exploratory
block: every factor in {it:namelist} loads on every indicator of the block, as
in {cmd:dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)}. If {it:namelist} names every
latent variable, the model is an exploratory factor analysis (EFA); if the
model has other factors, it is an exploratory structural equation model (ESEM),
subject to the conditions in
{help dwlsmv##esem:Exploratory blocks with other factors}. Give the option once
per block for a model with several blocks, as in {cmd:efa(F1 F2) efa(F3 F4)};
see {help dwlsmv##esemmb:Several blocks}. dwlsmv fits the
model, then rotates each block's loadings by oblique geomin. The rotated loadings and factor correlations are shown without
standard errors unless you ask for them with {opt se} or {opt ci}; the
covariance is stored in {cmd:e(V)} either way. See
{help dwlsmv##efa:Exploratory factor analysis}.

{phang}
{opt epsilon(#)} sets the geomin epsilon, a small positive number. The default
follows Mplus: .0001 with two factors, .001 with three and .01 with four or
more, by the number of factors in the block. It requires {opt efa()}. Given as an
option of the command it applies to every block; given inside
{opt efa()}, as in {cmd:efa(F3 F4, epsilon(.001))}, it applies to that block and
overrides the other. Epsilon is part of what the rotation
estimates: geomin applied to the same population at two epsilons gives
different values, so fits at different epsilons are not comparable without
saying so; see {it:Epsilon} under
{help dwlsmv##esemeps:Simulation evidence}. Report the value used,
which is stored for each block in {cmd:e(crit)}.

{phang}
{cmd:rotation(geomin)} names the rotation, for every block or, inside
{opt efa()}, for one. Oblique geomin is the default and the only rotation in
this version, so the option changes nothing. It requires {opt efa()}.

{phang}
{opt rstarts(#)} sets how many starting rotations are tried for each block; the
default is 30. It requires {opt efa()}.

{phang}
{opt se} displays the standard errors of the rotated loadings and factor
correlations, as matrices after the estimates. It requires {opt efa()}. The
caveat in {help dwlsmv##efase:Remarks on rotated standard errors} applies to
every number it shows.

{phang}
{opt ci} displays Wald confidence intervals, the estimate plus or minus z times
its standard error with z from {opt level()}, in brackets beside each estimate.
It requires {opt efa()}. With {opt efa()} no intervals are shown unless you give
{opt ci}. The intervals are not truncated, so the interval for a factor
correlation can extend beyond -1 or 1, and the output says so when it does. The
same caveat applies. {opt se} and {opt ci} may be combined.

{phang}
{opt sort} displays the rotated loadings by size instead of in the order of the
items. The items are grouped by the factor on which their absolute loading is
largest, and the largest come first within a group: the order of the command {cmd:sortl}
from SSC, used after {cmd:rotate}. An item with loadings on two factors is
listed once, with all its loadings in its row. The tables of {opt se} and
{opt ci} follow the same order; where {opt ci} shows one list per factor, because the
window is narrow, and with {opt standardized}, each factor's list is sorted by the
loadings on that factor (a table of {opt se} keeps the grouped order). With several blocks, each block is sorted by itself. Loadings on
factors outside the blocks are sorted only with {opt standardized}; otherwise
they are in the table {cmd:Parameters outside the block} (or {cmd:blocks}). It requires {opt efa()}. Only the
display changes: {cmd:e()} and {cmd:r(table)} keep their order. To sort the loadings of a
fit already in memory, type {cmd:dwlsmv, sort}.

{phang}
{opt thresholds} and {opt nothresholds} show or hide the thresholds in the
output of any fit. By default they are hidden, and shown when {opt invariance()}
constrains them across groups ({cmd:thresholds}, {cmd:metric} or
{cmd:scalar}). Hiding changes only what is displayed: {cmd:e(b)} and
{cmd:e(V)} are the same.

{phang}
{opt mindices} computes a modification index for each parameter that could be
added to the model, one at a time, shows the larger ones after the coefficient
table and stores all of them in {cmd:e(MI)}. It is not available with
{opt efa()}, {opt group()} or {opt invariance()}. On replay it needs a fit that
was run with {opt mindices}. The indices are exploratory; see
{help dwlsmv##mi:Modification indices}.

{phang}
{opt minchi2(#)} shows only the modification indices of at least {it:#}, a
number that is 0 or larger. The default is the 5% critical value of the
chi-squared distribution with 1 degree of freedom, 3.841. It requires
{opt mindices}, or on replay a fit that was run with it, and changes only what is
displayed.

{marker keepbound}{...}
{phang}
{opt keepbound} changes how the first stage treats a polychoric correlation
at the bound. The first stage looks for each correlation between -.999 and .999;
when the likelihood has no maximum inside that range, the estimate is
{it:at the bound}, which the first-stage message calls status 2. By default such a
pair makes {cmd:dwlsmv} abort with rc 3498, naming the pair. Under {opt keepbound}
these pairs are kept in the fit at
the bound, as lavaan does, and listed by variable name in the notes block. It
does not admit a 2x2 table with two empty cells on a diagonal or any other
failure status, and it has nothing to do with the one-empty-cell repair, which
is applied whether or not {opt keepbound} is set (see
{help dwlsmv##comparison:Comparison with lavaan and Mplus}). Its effect on standard
errors and on T3 is not established. If a fit aborts without {opt keepbound}
and the same data would pass the first stage with it, {cmd:dwlsmv} prints
{cmd:keep_bound = 1 above is the dwlsmv option keepbound.}

{phang}
{cmd:vce(cluster} {it:id}[{cmd:, jackknife} | {cmd:nojackknife}]{cmd:)} gives standard errors, intervals and tests that allow
persons in the same cluster, such as students in one school, to be alike. The estimates do not change. {it:id} is
a numeric or string variable. {opt jackknife} and {opt nojackknife} override the choice that {cmd:dwlsmv} makes from the
cluster sizes. See {help dwlsmv##cluster:Clustered data}.

{marker semopts}{...}
{phang}
{it:sem_options} are the {cmd:sem} options that change how the model is read,
such as {cmd:covariance()}, {cmd:variance()}, {cmd:latent()} and
{cmd:nocapslatent}. They are passed unchanged to {cmd:sem} when it reads the
model on the dummy data (with {cmd:noestimate}, and under
{cmd:metric(unitvariance)} also with {cmd:forcenoanchor} in a first pass).
{ifin} is not passed to {cmd:sem}.

{phang}
{bf:sem's estimation options are refused} with rc 198: {cmd:vce()} other than
{cmd:vce(cluster} {it:id}{cmd:)}, {cmd:method()}, {cmd:iterate()}, {cmd:technique()}, {cmd:tolerance()},
{cmd:ltolerance()}, {cmd:nrtolerance()}, {cmd:nonrtolerance}, {cmd:from()},
{cmd:startvalues()}, {cmd:startgrouping()}, {cmd:noivstart} and
{cmd:difficult}. {cmd:dwlsmv} estimates by DWLS, and its standard errors are
always the robust (sandwich) DWLS ones; {cmd:vce(cluster} {it:id}{cmd:)} adds the clustering to them.
{cmd:nolog} is accepted and has no effect.

{phang}
{opt level(#)} sets the confidence level of the intervals in the table, on
the fit and on replay, with or without {opt standardized}; see
{helpb estimation options##level():[R] Estimation options}.

{phang}
{opt standardized} replaces the coefficient table by the standardized
solution, with delta-method standard errors and one residual-variance row
{cmd:/var(e.}{it:y}{cmd:)} per indicator. It works on the fit and on replay.
Nothing is stored: {cmd:e()} is the same with or without it. See
{help dwlsmv##standardized:Standardized estimates}.


{marker output}{...}
{title:Output}

{p 4 4 2}
The header gives the number of observations, the metric line, T3 with its
degrees of freedom and p-value, the scaled RMSEA, CFI and TLI (see
{help dwlsmv##fitindices:Fit indices}), and SRMR (see
{help dwlsmv##residuals:Residuals}). When the fit did not converge it says so
first and reports no T3, p-value or fit index (see
{help dwlsmv##unconverged:A fit that does not converge}). The coefficient table
follows, in sections: {cmd:Loadings on} {it:F} (one per factor), {cmd:Structural}
({it:F2} {cmd:<-} {it:F1}), {cmd:Covariates} ({it:F} {cmd:<-} {it:x},
{it:y4} {cmd:<-} {it:x}), {cmd:Variances}, {cmd:Covariances}, and, with
{opt invariance()}, the intercepts, scales and factor means of the groups, then
the thresholds, one block per item; an empty section is not printed. The columns
are Estimate, Std. err., z, P>|z| and the Wald interval at {opt level()}
(normal theory; with {cmd:vce(cluster)} t in place of z, with the row's own degrees of freedom). Each row is labelled by the parameter's name without the
leading slash, so it can be found in {cmd:_b[]}. The marker loading shows as
{cmd:1  (marker)}; any other parameter you fixed (for example
{cmd:y2@.8} beside the marker's {cmd:y1@1}, or {cmd:cov(F1*F2@.2)}) shows as its value followed by
{cmd:(constrained)}. Parameters that the metric fixes are not listed: under
{cmd:metric(unitvariance)} the variance of each factor fixed at 1 (the
disturbance variance of a factor predicted by other factors), which the metric
line of the header states. The thresholds are not shown unless
{opt invariance()} constrains them or you give {opt thresholds}; a one-line note
says when they are hidden, and they are always in {cmd:e(b)}. The table is
display only: {cmd:e(b)}, {cmd:e(V)} and {cmd:e(Cns)} are unchanged, and
{cmd:r(table)} (the layout of {cmd:ereturn display}: rows
{cmd:b se z pvalue ll ul df crit eform}; {cmd:t} in place of {cmd:z} with {cmd:vce(cluster)}) holds every parameter of {cmd:e(b)}, hidden ones included,
after a replay. The table is 78 columns wide, and the label column grows with
the longest label up to {cmd:linesize} - 62; a longer label is cut with a
{cmd:~}.

{p 4 4 2}
{bf:With {cmd:efa()}} the coefficient table is replaced by matrices. After the header, a
line gives the rotation, its epsilon and how many of its starts converged. For each
block come {cmd:Rotated loadings} and {cmd:Factor correlations} or, for a
predicted block, {cmd:Disturbance correlations}. With several blocks, a heading such as
{cmd:Block b2 (F3 F4): predicted} names each block and its factors, and a block with
one factor shows its loadings only. {opt se} adds tables of standard errors after a
block's matrices; {opt ci} shows intervals. If the model has
anything besides the blocks, the usual coefficient table follows under
{cmd:Parameters outside the block} (or {cmd:blocks}), with the paths, outside loadings,
covariances and residual covariances. Notes on the rotation come last, for example on
several minima or on factors that tie in the order. See
{help dwlsmv##efa:Exploratory factor analysis}.

{p 4 4 2}
With {opt mindices}, the table of {help dwlsmv##mi:modification indices} comes next.

{p 4 4 2}
After the tables comes a single notes block, in this order:

{p2colset 8 12 12 2}{...}
{p2col:1.}if the first marker-metric fit triggered
{help dwlsmv##recovery:recovery}, what triggered it and whether it was
restarted from the unit-variance solution; if recovery was ineligible or
failed, why, and that the first fit is retained;{p_end}
{p2col:2.}under {opt keepbound}, the pairs included at the bound, by variable
name ({it:varA}{cmd:~~}{it:varB});{p_end}
{p2col:}the pairs given the one-empty-cell repair, by variable name with their
repaired correlation, the rule, and a note that its effect on standard errors
and T3 at small N is not established;{p_end}
{p2col:3.}polychoric correlations at or beyond 0.99 in absolute value (not
included at the bound), by variable name with their value, and a note that
such a value has several possible readings (near-duplicate items, strong skew,
too few observations) that the data cannot tell apart;{p_end}
{p2col:4.}the admissibility check of the solution and the diagnostic
notes, printed only when a condition is found;{p_end}
{p2col:5.}on every fit, the category counts: the fewest observations in any
lowest or highest category, and in any middle category, with their items.
These are descriptive only: no threshold is applied, and they are not a
warning or an admissibility check.{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:With {cmd:invariance()}.} The header names the level and the number of
groups and says that the factor variances are fixed at 1 in the first group
(the reference group). The table has one sub-table per group, titled
{cmd:Group} {it:k} {cmd:(}{it:varname} {cmd:=} {it:value}{cmd:)}, each with
its loadings, variances and covariances and, where the level estimates them,
the latent-response intercepts, scales and factor means; the thresholds
(hidden under {cmd:configural} unless you give {opt thresholds}) follow as one
table, one block per item, each threshold labelled with its group. A parameter
constrained equal across groups appears in every group with the same estimate
and standard error. The parameters a level fixes, which are conventions and not
results, are not listed, and a line under the table says so: the factor
variances fixed at 1, the intercepts fixed at 0, the scales fixed at 1 and the
means fixed at 0. They are in {cmd:e(b)} and {cmd:e(Cns)}. Names follow
{cmd:sem}'s {cmd:group()} form:
{cmd:y1:2.g#c.F} is y1's loading on F in the group with g = 2,
{cmd:/y1:2.g#c.cut1} its first threshold, {cmd:y1:2.g} its latent-response
intercept, {cmd:/scale(y1)#2.g} its latent-response scale and
{cmd:/mean(F)#2.g} the mean of F; the first group's tag reads {cmd:1bn.g}.

{p 4 4 2}
The notes block then lists, under {cmd:Group} {it:g} {cmd:(}{it:varname}
{cmd:=} {it:value}{cmd:):} and only for groups where they occur, the pairs
included at the bound, the one-empty-cell repairs, the correlations at or
beyond 0.99 and the admissibility check, followed by the note on equal degrees
of freedom, if any. The other diagnostic notes and the category counts are not
printed with groups in this version.

{p 4 4 2}
Further numerical diagnostics, ratios of singular values with no established
cutoff, are not printed; they are stored in {cmd:e()} (see
{help dwlsmv##results:Stored results}).

{p 4 4 2}
A one-line-per-indicator legend ({cmd:y3 = q7_anx}) follows any first-stage
message, since only the first stage uses positional labels: after an abort, and
before a fit that continues when a pair was kept at the bound or repaired. The
residual variances (Theta) appear only in the standardized table.

{p 4 4 2}
If the fit does not converge from its ULS starting values, it is run once
more from the model's initial starting values, and a note says so. The criteria
do not change. If that also fails, the first attempt is reported. A
{cmd:metric(marker)} fit takes no such retry; it has
{help dwlsmv##recovery:recovery} instead. A fit with {cmd:efa()} takes neither
the retry nor recovery, whatever {opt metric()} is.

{marker efastart}{...}
{p 4 4 2}
{bf:Starting values with efa().} The loadings of each {cmd:efa()} block start from a factor solution
computed from the items' correlations. There is no second attempt from other starting values. In
rare cases no usable starting values exist: they cannot be computed, or at them the model's parameters
cannot be told apart. {cmd:dwlsmv} then stops with return code 3498, says which of the two it was, and
posts nothing. This concerns the starting values, not whether the model is identified. It can happen
when an item is exactly uncorrelated with all the others and there are two or more factors, and, even
with one factor, when all items are uncorrelated.

{marker unconverged}{...}
{p 4 4 2}
A fit that does not converge is posted for inspection, with no inference:
inference is reported only for a converged solution, whether the model is a CFA,
an {cmd:efa()} fit, has several groups or a covariate. Under
{cmd:metric(marker)} such a fit, unless it has {cmd:efa()}, is first put through
{help dwlsmv##recovery:recovery}; a fit whose recovery succeeds converges and is
reported as any fit.

{p 4 4 2}
{bf:A fit that does not converge} is reported as follows. A
line in error colour directly under the title says that the optimizer did not
converge, and that the estimates are the last iterate and not a solution. With
{cmd:efa()} it adds that this can mean more factors than the data support, and to try
fewer factors. Under {cmd:metric(marker)} it says to refit with
{cmd:metric(unitvariance)}, adding, without {cmd:efa()}, that the recovery refit was
not attempted (the model is ineligible) or failed, as the notes say. That advice does
not apply when every factor is in an {cmd:efa()} block: {cmd:metric()} then has no
factor to scale, {cmd:e(metric)} is {cmd:unitvariance} whatever was specified, and the
advice is not shown. Without that advice, the message says that {cmd:dwlsmv} has no
option for other starting values.
No standard errors, T3, p-value or fit index is reported. {cmd:e(b)}
(and {cmd:e(Cns_b)}, which marks the fixed parameters) is posted, with
{cmd:e(converged)} equal to 0 and results that describe the model, the sample, the
first stage and, with {opt efa()}, the rotation of the last iterate;
{cmd:e(V)}, {cmd:e(T3)}, {cmd:e(p_T3)}, the fit indices and the
baseline's T3 are not, so {cmd:test}, {cmd:lincom} and {cmd:nlcom} have nothing
to work from. The table lists the last iterate, in the sections of the coefficient table but
with an Estimate column only: the marker loading shows as {cmd:(marker)} and any other fixed parameter as
{cmd:(constrained)}, under the title {cmd:Last iterate, not a solution; no standard errors}. The replay says the same;
{cmd:standardized} is not available for such a fit.

{p 4 4 2}
{bf:With a covariate}, the admissibility check and the diagnostic notes are described under
{help dwlsmv##covariates:Covariates}.


{marker fitindices}{...}
{title:Fit indices}

{p 4 4 2}
RMSEA, CFI and TLI are computed from T3 and its degrees of freedom, as
lavaan's {cmd:rmsea.scaled}, {cmd:cfi.scaled} and {cmd:tli.scaled}. The
baseline model for CFI and TLI has every threshold free in every group and
every polychoric correlation fixed at 0; it is computed from the sample
statistics, with no additional fit, and is stored in {cmd:e(T3_b)} and
{cmd:e(df_T3_b)}. With groups, RMSEA includes a factor of sqrt(G), the
number of groups, as in lavaan, and its sample-size divisor is N - G.

{p 4 4 2}
When T3 is at or below its degrees of freedom, RMSEA is 0 and CFI is 1; TLI
is not truncated and can exceed 1. When the model has 0 degrees of freedom,
all three are missing. When the baseline model's T3 is at or below its own
degrees of freedom, CFI and TLI are missing, since there is no excess misfit
to compare against; RMSEA does not depend on the baseline and is still
reported.

{p 4 4 2}
The baseline is the same for every invariance level fitted to the same
data, so CFI and TLI at different levels are relative to one common
reference. It is not, however, a restricted version of every level: a level
that equates thresholds across groups can fit the thresholds less well than
the baseline does.

{p 4 4 2}
Differences in CFI or RMSEA between invariance levels (ΔCFI, ΔRMSEA) are
descriptive, not a test. Each level's T3 carries its own scaling, so the
difference between two levels' T3 values is not a chi-squared difference
test, and ΔCFI can be positive when restrictions are added. To test one level
against another, use {helpb difftest}. No published ΔCFI or ΔRMSEA cutoff has
been validated for DWLS estimation with the T3 statistic; cutoffs developed for maximum
likelihood should not be assumed to carry over.


{marker residuals}{...}
{title:Residuals}

{p 4 4 2}
A residual is a pair's sample polychoric (tetrachoric) correlation minus the
correlation the model implies; the thresholds do not enter. For a converged
single-group fit without a covariate, {opt efa()} and an inadmissible fit
included, {cmd:dwlsmv} posts {cmd:e(Resid)}, the residuals as a p x p matrix
with diagonal 0; {cmd:e(Nresid)}, each residual divided by
sqrt(gamma_kk/N), where gamma_kk is the estimated asymptotic variance of the
pair's sample correlation, diagonal missing; and {cmd:e(srmr)}, the square
root of (the sum of the squared residuals over the p(p - 1)/2 pairs, divided
by p(p + 1)/2), as lavaan computes {cmd:srmr} for categorical indicators.
The header shows SRMR. A fit that did not converge, a fit with groups and a
fit conditional on a covariate post none of the three. They are computed when
the model is fitted; a replay shows what was posted.

{p 4 4 2}
SRMR is the overall discrepancy, in correlation units. The normalized
residuals show which pairs are reproduced worst relative to their sampling
precision, and the two can disagree. {helpb efacompare} shows SRMR and the
three largest normalized residuals for each number of factors.

{p 4 4 2}
The normalized residual is descriptive. Its denominator is the asymptotic
standard error of the sample correlation, not of the residual, so even in
large samples it is not standard normal when the model is correct. It serves
to rank the eligible pairs within a fit. It is not a formal z-test: no
critical value applies to it, 1.96 included. In sparse data and small samples
that standard error can itself be poorly estimated, for ordinary pairs too.

{p 4 4 2}
A pair whose two-way table had one empty cell repaired, or whose correlation
is held at the bound under {opt keepbound}, has no normalized residual: it is
missing in {cmd:e(Nresid)}. Its residual is in {cmd:e(Resid)} and counts in
SRMR.

{p 4 4 2}
With {help dwlsmv##cluster:vce(cluster)} gamma_kk takes the clusters into account, by the same method as the standard
errors, so {cmd:e(Nresid)} changes with the option and with {cmd:jackknife} or {cmd:nojackknife}. {cmd:e(Resid)}
and SRMR do not.

{p 4 4 2}
A pair with a free residual covariance has a residual of zero up to rounding,
and stays in {cmd:e(Resid)}, {cmd:e(Nresid)} and SRMR; see
{help dwlsmv##rescov:Residual covariances among indicators}.

{p 4 4 2}
With 0 degrees of freedom the residuals are posted as computed. Near zero,
they mean the model reproduces the correlations exactly; larger, they mean the
model does not reproduce them, as happens when no exact solution exists, which
T3 and the fit indices cannot show. No cutoff separates the two.


{marker standardized}{...}
{title:Standardized estimates}

{p 4 4 2}
Every latent response has unit variance in this model, so standardizing
rescales by the factor standard deviations only, sqrt(Phi_FF), where
Phi = (I-B)^-1 Psi (I-B)^-T is the factor covariance matrix. A loading
becomes lambda*sqrt(Phi_FF), a path beta*sqrt(Phi_FF/Phi_TT), and
thresholds are unchanged. The table shown by {opt standardized} has the same
sections, rows and labels as the coefficient table (every loading, structural
path, variance and covariance, with its standard error), plus:

{p2colset 8 12 12 2}{...}
{p2col:o}{cmd:/var(e.}{it:y}{cmd:)}, the residual variance of each
indicator's latent response, 1 - (Lambda Phi Lambda')_jj, already
standardized;{p_end}
{p2col:o}for an endogenous factor, {cmd:/var(e.}{it:F}{cmd:)} is 1 - R^2,
the share of its variance not explained by its predictors;{p_end}
{p2col:o}for two exogenous factors, {cmd:/cov(}{it:Fa}{cmd:,}{it:Fb}{cmd:)}
is their correlation;{p_end}
{p2col:o}for two endogenous factors, {cmd:/cov(e.}{it:Fa}{cmd:,e.}{it:Fb}{cmd:)}
is their disturbance correlation, psi_ab/sqrt(psi_aa*psi_bb): the correlation
of what their predictors leave unexplained, not the correlation of the two
factors, which is not shown. It is missing, with its standard error, unless
both disturbance variances psi_aa and psi_bb are above 0; no other row is
affected. Under {cmd:metric(unitvariance)} it equals the unstandardized
row.{p_end}
{p2col:o}for a residual covariance of two indicators,
{cmd:/cov(e.}{it:ya}{cmd:,e.}{it:yb}{cmd:)} is their residual correlation; see
{help dwlsmv##rescov:Residual covariances among indicators}.{p_end}
{p2colreset}{...}

{p 4 4 2}
An exogenous factor's {cmd:/var(}{it:F}{cmd:)} is 1, and a covariance fixed
at 0 stays 0. Rows the standardization makes constant are not shown; a line above
the table says so. Standard errors are the
delta method's, with the analytic Jacobian of the map. This is lavaan's
{cmd:std.all} (its default, which standardizes a disturbance covariance by the
disturbance variances); on the example data the standardized values and standard
errors match lavaan 0.7.3's under both metrics, for structural and for correlated
models. They also match on a second dataset, for a model with a disturbance covariance
between two endogenous factors.

{p 4 4 2}
{bf:With groups}, each group is standardized on its own scale, and its scaling
factor omega enters: a loading becomes omega*lambda*sqrt(Phi_FF), a threshold
omega*tau, an intercept omega*nu, a factor mean alpha/sqrt(Phi_FF), and
{cmd:/var(e.}{it:y}{cmd:)} is 1 - omega^2*(Lambda Phi Lambda')_jj. The
{cmd:/scale()} row is the constant 1. So equal raw parameters can have different
standardized values across groups, and the table says so wherever parameters are
tied. The constant rows are not shown (an exogenous factor's {cmd:/var(}{it:F}{cmd:)},
the {cmd:/scale()} rows, and the intercepts and means the level fixes at 0; the
title line of the table says so); each has a standard error of exactly 0. These match lavaan 0.7.2's {cmd:std.all}; Mplus's
STDYX with groups has not been compared. If a factor variance is at or below 0 in
a group, the solution is not defined and {opt standardized} stops with an error.

{p 4 4 2}
{helpb nlcom} on the posted {cmd:e(b)} and {cmd:e(V)} gives the same values
for a single quantity you write yourself. For a marker-identified exogenous
factor:

{p 8 8 2}
{cmd:nlcom _b[y2:F1]*sqrt(_b[/var(F1)])}

{p 4 4 2}
For an endogenous factor the total variance must be written out. For
{cmd:F2 <- F1}, Phi_F2F2 = beta^2 psi_F1F1 + psi_F2F2:

{p 8 8 2}
{cmd:nlcom _b[y5:F2]*sqrt(_b[F2:F1]^2*_b[/var(F1)] + _b[/var(e.F2)])}

{p 4 4 2}
Rescaling by psi, or skipping the rescaling under {cmd:metric(unitvariance)},
is wrong for every endogenous factor (see {help dwlsmv##metric:The metric}).
These two expressions were checked against lavaan's standardized solution on
the example data; any other expression is yours to write.


{marker refusals}{...}
{title:What sem reads and what dwlsmv refuses}

{p 4 4 2}
{bf:sem's own refusals} reach you as {cmd:sem}'s message and return code
(rc 498). Two of them enforce rules of this command: {cmd:var(F2@1)} on an
endogenous factor (a total variance) and any covariance with an error term,
such as {cmd:cov(F1*e.F2)}. The latter is {cmd:sem}'s general rule that no
error term may covary with an exogenous variable; the reasons are {cmd:sem}'s.
(The covariance of {cmd:F1} with {cmd:F2}'s disturbance alongside the path
{cmd:F2 <- F1} would also be rank-deficient, but that is not why {cmd:sem}
refuses it.) A disturbance covariance between two endogenous factors,
{cmd:cov(e.F2*e.F3)}, is accepted.

{p 4 4 2}
{bf:dwlsmv's own refusals} exit with a message and rc 198, except those listed
under {it:Refusals with rc 3498} below and a string variable in {opt group()}
(rc 109). {cmd:dwlsmv} refuses, among models that {cmd:sem} accepts:

{p2colset 8 12 12 2}{...}
{p2col:o}observed exogenous variables other than one binary 0/1 covariate
({cmd:(}{it:F}{cmd: <- }{it:x}{cmd:)} on a factor, {cmd:(}{it:y}{cmd: <- }{it:x}{cmd:)} on an
indicator); see {help dwlsmv##covariates:Covariates} for what is refused of the covariate itself;{p_end}
{p2col:o}a model with no latent factor;{p_end}
{p2col:o}a constraint that ties several parameters together (for example a
shared {cmd:@}{it:name}); only constraints fixing one parameter at a value are
accepted;{p_end}
{p2col:o}a constrained intercept ({cmd:_cons}); thresholds replace intercepts
for ordinal indicators;{p_end}
{p2col:o}a path between observed variables (an indicator on an indicator), or
a path from an observed variable that is not the covariate to a factor;{p_end}
{p2col:o}a constrained indicator residual variance {cmd:var(e.}{it:y}{cmd:)}:
residual variances are not parameters here, being
1 - (Lambda Phi Lambda')_jj, derived from the model;{p_end}
{p2col:o}a covariance of an indicator's residual with a factor,
{cmd:cov(e.}{it:y}{cmd:*e.}{it:F}{cmd:)}; a residual covariance of two
indicators is accepted with one group (see
{help dwlsmv##rescov:Residual covariances among indicators});{p_end}
{p2col:o}a variance or covariance of an observed variable;{p_end}
{p2col:o}a factor with no observed indicator and no path to another factor;
and a path out of such a factor fixed at a nonzero value (a second-order factor is
scaled by its variance, {cmd:var(G@1)});{p_end}
{p2col:o}a factor scaled by a loading or variance fixed at a value other than 1
(for example {cmd:y2@.5} or {cmd:var(F@2)}): a factor's scale is set by a
loading fixed at 1 or a variance fixed at 1;{p_end}
{p2col:o}{opt minchi2()} without {opt mindices};{p_end}
{p2col:o}a parameter {cmd:sem} reports that {cmd:dwlsmv} cannot read;{p_end}
{p2col:o}a model naming no observed variable in the data, and an invalid
{opt metric()};{p_end}
{p2col:o}a non-numeric (string) indicator; the message names it;{p_end}
{p2col:o}{cmd:sem}'s estimation options, {cmd:vce()} among them (see
{help dwlsmv##semopts:sem options}).{p_end}
{p2colreset}{...}

{p 4 4 2}
Features that cannot be combined are listed under
{help dwlsmv##notavailable:Not available in this version}.

{p 4 4 2}
{bf:Refusals with rc 3498.} A model that the identification check finds not
identified (see {help dwlsmv##secondorder:Second-order factors} and
{help dwlsmv##rescov:Residual covariances among indicators}), and {opt efa()}
blocks that predict each other in a loop. The aborts during estimation,
described next, give rc 3498 too, as do comparisons that {helpb difftest}
refuses because of the two models.

{p 4 4 2}
An estimation sample with no observations gives rc 2000. A loading fixed at 1
together with {cmd:var(F@1)} is accepted.

{p 4 4 2}
{bf:Aborts during estimation} keep their own messages. A first-stage
(threshold and polychoric) abort is rethrown as rc 3498, followed by a legend
mapping the positional labels {cmd:y1}, {cmd:y2}, ... in the message to your
variable names, a line pointing to
{help dwlsmv##comparison:Comparison with lavaan and Mplus}, and, when it
applies, the {opt keepbound} line above. When the model-identification step
aborts because a factor has no scale, {cmd:dwlsmv} adds, for each such factor,

{p 8 8 2}
{cmd:Factor F has no fixed scale: fix one of its loadings at 1,}{break}
{cmd:e.g. (F -> y@1 ...), or specify metric(unitvariance).}

{marker unanchored}{...}
{p 4 4 2}
{bf:A factor that sem leaves unanchored.} In

{p 8 8 2}
{cmd:(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y1@1 y2@1 y3@1 y4@1 y5@1 y6@1)}

{p 4 4 2}
(a random intercept {cmd:G}), {cmd:sem} anchors neither {cmd:F1} nor
{cmd:F2}: its constraints are only {cmd:G}'s six. {cmd:dwlsmv} keeps that
reading, so the fit aborts with the no-scale message for {cmd:F1} and
{cmd:F2}. Either anchor {cmd:F1} and {cmd:F2} yourself, or specify
{cmd:metric(unitvariance)}, which leaves {cmd:G} alone (you normalised it) and
fixes the variances of {cmd:F1} and {cmd:F2}. {cmd:G} orthogonal to {cmd:F1}
and {cmd:F2} must be written ({cmd:cov(G*F1@0) cov(G*F2@0)}); {cmd:sem}'s
default frees those covariances. With unit variance and the {cmd:F1}-{cmd:F2}
covariance free, this model loses rank at the default starting values only;
{cmd:dwlsmv} accepts it and starts the fit at a second point.


{marker notavailable}{...}
{title:Not available in this version}

{p 4 4 2}
{cmd:dwlsmv} refuses the following with rc 198 (weights: rc 101), and {helpb difftest} refuses its
comparisons with rc 3498:

{p2colset 8 12 12 2}{...}
{p2col:o}{opt group()} without {opt invariance()};{p_end}
{p2col:o}with {opt invariance()}: structural paths between factors, {cmd:partial()} and
{cmd:ginvariant()}; and {cmd:invariance(scalar)} when any factor has only binary
indicators (see {help dwlsmv##invariance:Measurement invariance across groups});{p_end}
{p2col:o}with a {help dwlsmv##covariates:covariate}: {opt group()},
{opt standardized}, {opt keepbound}, {opt efa()}, a second-order factor, or {helpb difftest}
(difference tests with a covariate are refused until their finite-sample size has been studied);{p_end}
{p2col:o}with a {help dwlsmv##secondorder:second-order factor}: {opt group()} and
{opt invariance()}, {opt efa()}, a
covariate, equality constraints on the paths from a second-order factor, and {helpb difftest}
against a model without one;{p_end}
{p2col:o}a {help dwlsmv##rescov:residual covariance among indicators} with more than one group;{p_end}
{p2col:o}{opt mindices} with {opt efa()}, {opt group()} or {opt invariance()};{p_end}
{p2col:o}with {help dwlsmv##efa:efa()}, alone or with other factors: a partial block,
constraints on a block's loadings or factor covariances, {opt group()},
{opt invariance()}, a covariate, a second-order factor, {opt mindices},
and {helpb difftest};{p_end}
{p2col:o}an indicator of a predicted {opt efa()} block that also loads on an outside factor
(see {help dwlsmv##esemcond:Conditions for an ESEM fit});{p_end}
{p2col:o}a rotation other than oblique geomin;{p_end}
{p2col:o}with {help dwlsmv##cluster:vce(cluster id)}: {opt keepbound}, {opt mindices} and a covariate; and clusters
with members in more than one group (rc 459);{p_end}
{p2col:o}sampling weights, which are planned for a later version. Weights are refused by Stata's own message, rc 101.{p_end}
{p2colreset}{...}

{p 4 4 2}
Some results are not reported for some models, without a refusal: for a model with a covariate, see
{help dwlsmv##covariates:Covariates}; with groups, see {help dwlsmv##output:Output} and
{help dwlsmv##results:Stored results}.


{marker metric}{...}
{title:The metric: marker versus unit variance}

{p 4 4 2}
{cmd:metric(marker)} is {cmd:sem}'s normalisation, and lavaan's and Mplus's
default too: each factor's first-listed indicator has its loading fixed at 1.

{p 4 4 2}
{cmd:metric(unitvariance)} applies only to factors you did not normalise (by a
fixed loading or a fixed variance; a fixed covariance is not a normalisation).
For each of them {cmd:dwlsmv} adds {cmd:var(F@1)}, or {cmd:var(e.F@1)} when
{cmd:F} is endogenous, and has {cmd:sem} read the model again.

{p 4 4 2}
{bf:Unit variance fixes the disturbance variance psi of an endogenous factor,}
{bf:not its total variance.} The factor covariance matrix is derived,
Phi = (I-B)^-1 Psi (I-B)^-T. For an exogenous factor psi and Phi are the same
number. For an endogenous factor they differ by the explained variance, and
its total variance is not 1. On the example data ({cmd:dwlsmv_example.dta}, two factors,
{cmd:F2 <- F1}), lavaan 0.7.2 with unit-variance identification gives
Var(F2) = beta^2 + 1 = 1.2800 at beta = 0.5291, while Var(F1) = 1. This is
also {cmd:sem}'s convention: it refuses {cmd:var(F2@1)} for an endogenous
factor and requires {cmd:var(e.F2@1)}. Consequently {cmd:metric(unitvariance)}
is not a standardized solution: it changes which parameters are estimated,
not how a fitted solution is displayed, and an endogenous factor's loadings
still change on standardization.

{p 4 4 2}
A factor with no observed indicator (a second-order factor) is scaled by its
variance under either metric; see
{help dwlsmv##secondorder:Second-order factors}.

{p 4 4 2}
The header states the metric: "marker (first-listed indicator)" or "factor
variances fixed at 1 (for a factor predicted by other factors, its residual
variance)".


{marker recovery}{...}
{title:Recovery of a marker-metric fit}

{p 4 4 2}
Under {cmd:metric(marker)} the free
loadings start from the same positive value. When an indicator loads
negatively (a reverse-keyed item), the fit can stop at a degenerate point that
has not converged, although the same model under {cmd:metric(unitvariance)}
reaches the proper solution.

{p 4 4 2}
{cmd:dwlsmv} therefore checks the first marker-metric fit. Any one of these
triggers recovery:

{p2colset 8 12 12 2}{...}
{p2col:o}the fit did not converge;{p_end}
{p2col:o}the solution is inadmissible: a negative residual variance, a factor
correlation beyond -1 or 1, a factor covariance matrix or an implied correlation
matrix that is not positive definite, a residual covariance matrix that is not
positive semidefinite, a singular I - B (the matrix of paths among factors), or
thresholds out of order;{p_end}
{p2col:o}the data did not determine all parameters reliably: the weighted
derivative matrix is numerically rank deficient at the estimate.{p_end}
{p2colreset}{...}

{p 4 4 2}
{cmd:dwlsmv} then fits the same model
under unit variance on the same first-stage results, transforms that solution
to the marker metric, and fits the marker model again from that point. With
c_F the marker indicator's loading under unit variance, loadings are divided
by c_F, a regression of F on G is multiplied by c_F/c_G, and a (co)variance
psi_FG by c_F*c_G. The unit-variance fit only supplies starting values: the
reported fit is the final marker fit, and nothing is chosen by comparing fits.

{p 4 4 2}
Recovery applies only to {cmd:metric(marker)}. It is attempted only when the
transformation is exact for the model: every factor has exactly one fixed
nonzero loading, equal to 1; no factor (disturbance) variance is fixed; and
every other fixed loading, regression or covariance is 0. Otherwise the model
is ineligible, and the note names the reasons.

{p 4 4 2}
For a model with a covariate, see {help dwlsmv##covariates:Covariates}.

{p 4 4 2}
Recovery succeeds when the final marker fit converges; its admissibility
check and diagnostic notes are reported as for any fit, so a genuine Heywood
case remains flagged. It fails when the unit-variance fit does not converge,
when some c_F is 0 or not finite, when the final fit does not converge, or
when any step of it stops with an error. The first marker fit is then
reported unchanged, with its own warnings.

{p 4 4 2}
{cmd:e(recovery)} records the outcome: {cmd:none} (not needed, or
{cmd:metric(unitvariance)}), {cmd:recovered}, {cmd:ineligible} or
{cmd:failed}. {cmd:e(converged)} and {cmd:e(iterations)} are those of the
reported fit. There is no option to turn recovery off.

{p 4 4 2}
When recovery is {cmd:ineligible} or {cmd:failed}, refit with
{cmd:metric(unitvariance)}, or reverse-code the negatively loading items, or
choose as marker an indicator that loads positively (list it first).


{marker covariates}{...}
{title:Covariates}

{p 4 4 2}
One observed variable may appear as a {it:covariate}: a binary variable coded 0 and 1, written as a
{cmd:sem} path to a factor, {cmd:(}{it:F}{cmd: <- }{it:x}{cmd:)}, or to an indicator,
{cmd:(}{it:y}{cmd: <- }{it:x}{cmd:)}. The model is then fitted conditional on {it:x}: the
thresholds are those at {it:x} = 0, {cmd:(}{it:F}{cmd: <- }{it:x}{cmd:)} is the effect of {it:x}
on the factor, and {cmd:(}{it:y}{cmd: <- }{it:x}{cmd:)} is its direct effect on the indicator's
latent response (minus a threshold shift). When {it:x} marks the second of two groups, the
slope of {it:F} on {it:x} is the difference
in the mean of the factor between the groups.

{p 4 4 2}
{bf:Fixed effects.} A path written with {cmd:@}, as in {cmd:(}{it:F}{cmd: <- }{it:x}{cmd:@.4)},
fixes that coefficient at the value, which is a number in the model's own units, not a
standardized coefficient: {cmd:(}{it:F}{cmd: <- }{it:x}{cmd:@}{it:c)} fixes the effect of {it:x} = 1 against
{it:x} = 0 on the factor at {it:c} factor units (with {cmd:metric(unitvariance)}, {it:c} disturbance standard
deviations; with the marker metric, units of the marker indicator's latent response), and
{cmd:(}{it:y}{cmd: <- }{it:x}{cmd:@}{it:c)} fixes the direct effect on {it:y}'s latent response, whose
conditional variance is 1, at {it:c}, so the threshold shift is {it:-c}. A fixed path is shown in the table, under
Covariates, as its value followed by {cmd:(constrained)}, with no standard error and a row in {cmd:e(Cns)}; it is not an estimated parameter, so it
adds one degree of freedom. {cmd:(}{it:F}{cmd: <- }{it:x}{cmd:@0)} is dropped by {cmd:sem} and adds no row: it is the
same model as no effect of {it:x} on {it:F}. A path fixed at a value other than 0 also fixes the factor's
orientation under {cmd:metric(unitvariance)}: the loadings are not reflected to make the first one positive. A limitation follows: if the sign of the fixed value
is opposite to the orientation the starting values imply, the fit can report convergence at a local optimum whose
test statistic is much larger than that of the same model with the opposite sign, whose mirror-image solution
(every loading reversed) would fit equally well. To avoid it, fix the value with the other sign and reverse the
interpretation of the factor, or use the marker metric, where the orientation is set by the marker loading, fixed
at 1. This was observed on one test dataset; how often it happens has not been studied.

{p 4 4 2}
{bf:Covariance with the factors.}
{cmd:sem} lets an observed exogenous {it:x} covary
with every exogenous factor; {cmd:dwlsmv} does not take that covariance as a parameter, so for each
exogenous factor write the path from {it:x} or fix the covariance at zero with the {cmd:sem} option
{cmd:cov(}{it:x}{cmd:*}{it:F}{cmd:@0)}.

{p 4 4 2}
{bf:What is refused, with rc 198.} More than one observed exogenous variable; a covariate that
is not numeric, not coded 0 and 1 in the
estimation sample, or constant; a constrained variance or mean of the covariate; and a covariance
of the covariate with a factor that is free or fixed at a value other than 0. What a covariate cannot be
combined with is under {help dwlsmv##notavailable:Not available in this version}.

{p 4 4 2}
{bf:What is reported.} The statistic,
degrees of freedom and p-value are reported (not when the fit did not converge, see
{help dwlsmv##output:Output}), but no baseline model and no RMSEA, CFI or TLI (these would need their own derivation and validation).
Such a fit
posts no {cmd:e(rmsea_s)}, {cmd:e(cfi_s)}, {cmd:e(tli_s)}, {cmd:e(T3_b)}, {cmd:e(df_T3_b)},
{cmd:e(srmr)}, {cmd:e(Resid)}, {cmd:e(Nresid)} or {cmd:e(bound)}; it does post {cmd:e(gamma_ratio)}, {cmd:e(gamma_ratio_raw)},
{cmd:e(gamma_rank)} and {cmd:e(bread_ratio)}.

{p 4 4 2}
{bf:Admissibility with a covariate.} The admissibility check is run on every fit
conditional on a covariate, converged or not, at the reported estimates, and its
notes appear in the notes block as for any fit, after the note on
{help dwlsmv##recovery:recovery} when it was triggered.

{p 4 4 2}
{bf:Diagnostics with a covariate.} The notes on the sampling covariance of the
thresholds, slopes and correlations (Gamma), on the identification of the parameters
at the estimate (the weighted derivative matrix) and the category counts are
produced for a model with a covariate as for any fit, and the four stored values
{cmd:e(gamma_ratio)}, {cmd:e(gamma_ratio_raw)}, {cmd:e(gamma_rank)} and
{cmd:e(bread_ratio)} are posted. A response pattern is then the set of responses
together with the value of the covariate. The category counts are shown pooled and,
in addition, within each value of the covariate, with the two group sizes: the
standard error of a slope depends on the counts within each group, which the pooled
counts do not show.

{p 4 4 2}
{bf:Limitation.} The check for thresholds that move together on every observation
is not carried out with a covariate. An item that is an exact function of another
item and the covariate (for example equal to it at covariate = 0 and to its reverse
at covariate = 1) is accepted, makes the sampling covariance lose rank exactly, and
is not named in a note; it shows only as a value near 1e-16 of
{cmd:e(gamma_ratio)}. Gamma is never inverted, so standard errors and the test
statistic are still produced.
Whether the standard errors and the test statistic are accurate when Gamma has lost
rank in this way has not been established.

{p 4 4 2}
{bf:Recovery of a marker-metric fit.} With a covariate {help dwlsmv##recovery:recovery} is the same, with the effect of the covariate on
a factor (the {cmd:gamma} of {cmd:(F <- x)}) multiplied by c_F, and the effect
of the covariate on an indicator (the {cmd:kappa} of {cmd:(y <- x)}) and the
thresholds unchanged. A model that fixes such an effect on a factor at a
nonzero value is ineligible, because the value means something different in
the two metrics; one fixed at 0, and a fixed effect on an indicator of any
value, stay eligible. The same three causes trigger recovery as without a
covariate.

{p 4 4 2}
{bf:Modification indices.} RS, p and EPC (see {help dwlsmv##mi:Modification indices}) are computed for the model conditional on the
covariate. sEPC is missing, because the standardized solution of such a model has
not been derived.


{marker cluster}{...}
{title:Clustered data}

{p 4 4 2}
Students in the same school, or answers collected by the same interviewer, are more alike than answers
from unrelated persons. The usual standard errors ignore this and are then often too small.
{cmd:vce(cluster} {it:id}{cmd:)} takes the clustering in the variable {it:id} into account in the standard errors, the
intervals, T3, the fit indices based on T3, and {helpb difftest}. The estimates themselves do not change.

{phang2}{cmd:. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), vce(cluster school)}{p_end}

{p 4 4 2}
{bf:Which variable.} The clusters must be independent of each other. For students in classes in schools, give the
school, not the class. A person whose {it:id} is missing is left out of the sample. With {opt group()}, all members of a
cluster must be in the same group; clusters shared between groups are refused, rc 459. If the same numbers were used
again in each group for different clusters, make them unique first, for example with
{cmd:egen newid = group(country school)}.

{p 4 4 2}
{bf:What the model describes.} One set of parameters for all persons, pooled over the clusters. It does not
separate relations within clusters from relations between clusters. If the size of a cluster is related to the answers, large
clusters weigh more in what is estimated.

{p 4 4 2}
{bf:The effective number of clusters.} A few large clusters count for less than their number suggests. The
output therefore shows, above the table, the number of clusters and an effective number, computed from the cluster sizes. With equal sizes and one group it is the number of
clusters. 25 schools with 20 students and 5 schools with 100 students are 30 clusters, but only about 8 effective
ones. With groups it is the smallest number of any group. Below 20 the output shows a warning.

{p 4 4 2}
{bf:Few clusters: the jackknife.} Below 20 effective clusters, standard errors and {cmd:difftest} use a jackknife: the
thresholds and correlations are computed again without each cluster in turn. The model is not fitted again. This is
more accurate with few clusters, and takes longer with many items: about half a minute for 40 items and 50 clusters. The result is
kept in memory, so further models for the same items and {cmd:difftest} do not repeat it. From 20 on, the
jackknife is not used. {cmd:vce(cluster} {it:id}{cmd:, jackknife)} and {cmd:vce(cluster} {it:id}{cmd:, nojackknife)} override this
choice. Below 20 effective clusters {opt nojackknife} probably gives standard errors that are too small and too many
significant difference tests; it is meant for quick looks. If a category is used in one cluster only, the
jackknife is not possible; {cmd:dwlsmv} then stops, rc 459, and names the item and the cluster. Combine categories in that case.

{p 4 4 2}
{bf:Degrees of freedom.} The table shows t instead of z, and each parameter has its own degrees of freedom, stored in
{cmd:e(df_b)}. The smallest is {cmd:e(df_r)}, which {helpb test}, {helpb lincom}, {opt standardized} and
{helpb dwlsmv_estat:estat reliability} use. ({cmd:lincom} rounds it to a whole number first, and {cmd:nlcom} uses the normal
distribution.) T3 keeps its chi-squared distribution and includes a correction for few
clusters; {cmd:e(T3_unc)} is the value without it.

{p 4 4 2}
{bf:How well it works: intervals.} These figures come from our own simulations, with 6 to 40 items in two to five
categories. The 95% intervals of loadings, thresholds and paths contained the true value in about 93% to 98% of samples, with and
without the jackknife. Factor correlations do slightly worse between 20 and 26 effective clusters, where the
jackknife is not used by default: about 93% (91% to 95%). {opt jackknife} raised this to about 94.5%, so add it when factor
correlations matter and there are 20 to 30 effective clusters. For rotated loadings and
factor correlations with {opt efa()}, intervals contained the true value less often, 90% to 96%, with and without
clustering, and those of small cross-loadings under geomin clearly less often
(see {help dwlsmv##efase:Rotated standard errors}).

{p 4 4 2}
{bf:How well it works: difftest.} Tests at the 5% level rejected true restrictions in 1.9% to 7.5% of samples from 20 effective
clusters on. Below 20, with the jackknife, it was .7% to 8%, on average 3.4%, and less with many items. So a result that is not
significant says less when the effective number is small.

{p 4 4 2}
{bf:How well it works: T3 as test of fit.} This is the least reliable part with few clusters; read it with
care below about 50 clusters. At the 5% level it rejected true
models{p_end}
{phang2}o  too often: in 8% to 12% of samples with 3 to 5 effective clusters in a group, with five skewed categories and 5
effective clusters, and with 20 or 30 items and 20 equal clusters; and in up to 18% when a group had only 10
clusters. With 30 items it was still up to 10% at 30 clusters;{p_end}
{phang2}o  too rarely, in 1% or less, with 30 or more items and clusters of unequal size. It is not blind there: with 30
items, a model that left out small cross-loadings was rejected in 53% of samples with 30 clusters and 95% with 50.{p_end}

{p 4 4 2}
{bf:Fewer than 10 clusters.} With fewer than 10 effective clusters, do not rely on T3 as a test of fit, or on RMSEA, CFI
and TLI, which are computed from it: T3 rejected true models in anywhere from under 1% to 16% of samples. Intervals and
{cmd:difftest}, which use the jackknife there, held up better, but {cmd:difftest} often misses real differences. With
fewer than 10 actual clusters in a group, none of these methods has been tested.

{p 4 4 2}
{bf:Fit indices.} RMSEA, CFI and TLI keep their formulas, but T3 changes, so they shift with clustering and share the limits of
T3 with few clusters. Usual cutoffs are then even harder to apply than without it. SRMR, shown for models with one group, does not
depend on T3 and is the same with and without {opt vce()}.

{p 4 4 2}
{bf:Other programs.} lavaan and Mplus give different standard errors and tests by design: for few clusters,
by default, neither goes beyond the factor J/(J - 1), J the number of clusters, and Mplus also uses other weights, so that its estimates differ too. Mplus also has a
jackknife of its own (REPSE), which gave nearly the same standard errors as ours on one data set but no test of fit.

{p 4 4 2}
{bf:Not available with} {cmd:vce(cluster)}: {opt keepbound}, {opt mindices}, a covariate, and clusters shared between groups. Sampling
weights are planned for a later version.


{marker secondorder}{...}
{title:Second-order factors}

{p 4 4 2}
{bf:What one is.} A factor with no observed indicator and a path to other
factors is a second-order factor: {cmd:(G -> F1 F2 F3)}, where each {cmd:F} is
measured by indicators, as in {cmd:(F1 -> y1 y2 y3)}. Write it as any {cmd:sem}
path. Second-order factors are available for a single group only.

{p 4 4 2}
{bf:Scale.} A second-order factor is scaled by its variance, not by a
loading. Under {cmd:metric(marker)}, the first-order factors are scaled by their
marker indicators as usual, and {cmd:dwlsmv} adds {cmd:var(G@1)} for each
second-order factor you did not normalise ({cmd:var(e.G@1)} if {cmd:G} is itself
predicted by another factor), has {cmd:sem} read the model again, and prints one line:

{p 8 8 2}
{cmd:Note: G has no observed indicator and is scaled by its variance, var(G@1); sem's default fixes the path to its first child at 1 instead. Standardized estimates are the same.}

{p 4 4 2}
With several such factors the line names them together, in the plural. If you
write {cmd:var(G@1)} yourself, the model is the same and there is no line.
{cmd:sem}'s default, the path to the first child fixed at 1, is not used. Under
{cmd:metric(unitvariance)} the factor's variance is fixed at 1 as for any factor
you did not normalise, and there is no such line. A path out of {cmd:G} fixed at a nonzero
value is refused (below), because it would be a second scale for {cmd:G}.

{p 4 4 2}
{bf:What is accepted.} {cmd:G} over three or more first-order factors; two
correlated second-order factors; a first-order factor outside the hierarchy,
which may covary with {cmd:G} or be regressed on it; a first-order factor with
two indicators; and an indicator that also loads on {cmd:G} (a
factor with an indicator is scaled as any such factor is, by its marker or
under {cmd:metric(unitvariance)}).

{p 4 4 2}
{bf:What is refused, with rc 198.} A path out of a factor with no
indicator fixed at a nonzero value, for example {cmd:(G -> F1@1 F2 F3)}, with a message that names {cmd:var(G@1)};
and a factor with no indicator and no path to another factor. The same message
for a nonzero fixed path is given under both metrics, and whether or not you
wrote {cmd:var(G@1)}.

{p 4 4 2}
{bf:What is refused as not identified.} The model-identification check refuses
some models that {cmd:dwlsmv} otherwise accepts: {cmd:G} over exactly two
first-order factors with no further constraint, a first-order factor with a
single indicator, and two uncorrelated second-order factors. The refusal exits
with rc 3498; it says that the model appears not to be identified, how many free
parameters it has and how many the data seem to determine, and lists the
parameters that seem to trade off against one another. These directions are a diagnostic
at trial values, not a proof that the model is unidentified.

{p 4 4 2}
{bf:G over exactly three.} Such a model fits exactly as well as the model in
which the three first-order factors are simply correlated, since three
correlations are carried by three paths. When the fit is improper, that is,
some disturbance variance of a first-order factor is negative, {cmd:dwlsmv}
adds this to the admissibility note, after the lines about the variances:

{p 8 8 2}
{cmd:G has exactly three first-order factors (F1, F2, F3), so this model fits exactly as well as one in which those three factors are simply}
{cmd:correlated. The negative disturbance variance means their correlations cannot be represented by a proper second-order factor.}

{p 4 4 2}
Under {cmd:metric(unitvariance)}, a fit with a second-order factor that does not
converge is followed by this note:

{p 8 8 2}
{cmd:This model has a second-order factor. With metric(unitvariance) its first-order factors cannot have a negative disturbance variance; with}
{cmd:metric(marker) they can, so a fit that needs one may converge there.}

{p 4 4 2}
{bf:The disturbance-variance check.} For every free diagonal element of Psi, in
every model and not only second-order ones, {cmd:dwlsmv} classifies the
estimate against a numerical band computed at the solution: a value within the
band, of either sign, is reported as zero within numerical error and is not
called inadmissible; below the band it is reported as negative. A fixed variance and a fit that did not
converge are not checked. The lines are printed inside the admissibility note.
Where the standardized loading is defined by a single path (one group, one
structural parent of the factor), the line gives it:

{p 8 8 2}
{cmd:F1: disturbance variance -0.3200 is negative; its standardized loading on G is 1.2600, above 1.}{break}
{cmd:F1: disturbance variance is zero within numerical error; its standardized loading on G is 1.}

{p 4 4 2}
An exogenous factor's line says "variance", not "disturbance variance". If the band cannot be computed (a
singular information matrix), the line gives the sign only and says so. With no other
admissibility finding, a negative line brings the note's own header, and a line that is only
zero within numerical error gets the header {cmd:Disturbance variances:}. This check is not
itself one of the causes of {help dwlsmv##recovery:recovery}, but a negative variance also makes
the factor covariance matrix not positive definite, which is.

{p 4 4 2}
{bf:Sign.} After the first-order factors are oriented, a second-order factor is
reflected when the sum of its standardized paths to its first-order factors
is negative, so that the paths are reported with a positive sum under both
metrics; a sum of exactly 0 leaves it as fitted. Each second-order factor is
treated separately. A second-order factor with an indicator keeps the rule for any factor with indicators.

{p 4 4 2}
{bf:Recovery.} Under {cmd:metric(marker)} a second-order factor takes part in
{help dwlsmv##recovery:recovery} like any other, with c_G = 1: its variance is 1
under both metrics. When recovery fails and the converged first fit has a
disturbance variance classed negative, the note says why:

{p 8 8 2}
{cmd:The marker-metric fit produced an invalid solution: F1 has a negative disturbance variance. A restart from the unit-variance solution,}
{cmd:transformed to the marker metric, was attempted but failed. The first fit is retained. Its negative disturbance variance cannot be represented}
{cmd:by the unit-variance parameterization, although the first fit itself converged.}

{p 4 4 2}
It is followed by a line naming the step that failed. "Variance" replaces
"disturbance variance" for a factor with no path into it, and several factors are listed.

{p 4 4 2}
{bf:Standardized estimates} are available for a second-order model, with the
paths from {cmd:G} to its first-order factors standardized as any structural
path (see {help dwlsmv##standardized:Standardized estimates}); they agree with
lavaan's {cmd:std.all}.

{p 4 4 2}
{bf:Comparing with {cmd:difftest}.} {helpb difftest} between a model with a
second-order factor and one without, for example its correlated-factor parent,
is refused, with rc 3498:

{p 8 8 2}
{cmd:dwlsmv check 8 (}{it:name0} {cmd:in} {it:name1}{cmd:): one model has a second-order factor and the other does not. DIFFTEST across}
{cmd:these structures (for example a second-order model against its correlated-factor parent) is not available in this version; it is planned}
{cmd:once its reference distribution is established (spec Module 12, B3.9).}

{p 4 4 2}
This is a limit of this version. Each such comparison needs its nesting, its
identification and its reference distribution established before it is offered.
A pair of second-order models is judged as any pair is.

{p 4 4 2}
What a second-order factor cannot be combined with is under
{help dwlsmv##notavailable:Not available in this version}.


{marker oneitem}{...}
{title:Factors with one indicator}

{p 4 4 2}
A single item can take part in the paths among factors through a factor {cmd:G}
of its own, {cmd:(G -> y13@1)}. The data say little or nothing about the variance of such a
factor, so you usually have to fix it. Write the {cmd:@1} on the loading as well: with only the variance
fixed, at a value other than 1, {cmd:G} is refused with rc 198. The examples use
{cmd:dwlsmv_example_so.dta} (see {help dwlsmv##examples:Examples}).

{phang2}{stata "use dwlsmv_example_so.dta, clear":. use dwlsmv_example_so.dta, clear}{p_end}

{p 4 4 2}
{bf:The item as the outcome.} Fix the disturbance variance of {cmd:G}:

{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (G <- F1 F2), var(e.G@.2)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (G <- F1 F2), var(e.G@.2)}{p_end}

{p 4 4 2}
Without {cmd:var(e.G@}{it:v}{cmd:)} the model is not identified (rc 3498), because no correlation
depends on that variance. The value {it:v} does not change the paths, their standard errors or
the test statistic. It changes the standardized results for {cmd:G} and {cmd:y13}, and whether the solution is
admissible: use a value above 0 that leaves {cmd:/var(e.y13)} above 0.

{p 4 4 2}
{bf:A known reliability, for an outcome.} The reliability here is that of the item's latent
response, not of its observed categories. It is 1 minus {cmd:/var(e.y13)} in the standardized table, that is,
{it:v} plus the variance that the predictors explain. To set it, fit once with any {it:v} and look at that row:

{phang2}{stata "dwlsmv, standardized":. dwlsmv, standardized}{p_end}

{p 4 4 2}
Then refit with {it:v} + {cmd:/var(e.y13)} - (1 - reliability). Here {cmd:/var(e.y13)} is .4884, so for a
reliability of .7 the value is .2 + .4884 - .3 = .3884:

{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (G <- F1 F2), var(e.G@.3884)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (G <- F1 F2), var(e.G@.3884)}{p_end}

{p 4 4 2}
The reliability must be larger than the explained variance. The standard errors treat it as known.

{p 4 4 2}
{bf:Without a factor for the item.} If you do not correct for unreliability, the item can load on its predictors
instead. This is the same model, with the same fit:

{phang2}{stata "dwlsmv (F1 -> y1 y2 y3 y13) (F2 -> y4@1 y5 y6 y13)":. dwlsmv (F1 -> y1 y2 y3 y13) (F2 -> y4@1 y5 y6 y13)}{p_end}

{p 4 4 2}
The {cmd:@1} on {cmd:y4} is needed for the same unstandardized coefficients. Without it, {cmd:y13} becomes the marker of
{cmd:F2}, because it is named earlier in the model than {cmd:y4}. With {opt efa()}, use {cmd:G}: an item
that loads on the factors of a block belongs to the block and takes part in its rotation.

{p 4 4 2}
{bf:The item as a predictor.} Fix the variance of {cmd:G} at the reliability itself:

{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (F1 F2 <- G), var(G@.8)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y13@1) (F1 F2 <- G), var(G@.8)}{p_end}

{p 4 4 2}
Unlike for an outcome, this value can change the paths and the test statistic, because {cmd:G} then has to
explain the correlations among the factors it predicts. {cmd:var(e.y13@.2)} is refused, because residual variances are not
parameters here. If you leave the variance of {cmd:G} free, it can be estimated only from those correlations. Some such
models are not identified (rc 3498), and others may not converge, for example when {cmd:G} predicts a single factor.

{p 4 4 2}
{bf:Reverse-coded markers.} {help dwlsmv##recovery:Recovery} is not attempted when a factor's
variance is fixed. If the marker of another factor is coded in the opposite direction to its other items, the
fit may therefore not converge. Use {cmd:metric(unitvariance)}, which leaves the scale you gave {cmd:G} as it is, or
choose a marker coded like the other items.

{p 4 4 2}
{bf:Known limitation: two such factors with} {opt efa()}{bf:.} When two one-indicator factors with free variances predict the
same factors, and some of these are in an {opt efa()} block, {cmd:dwlsmv} stops with rc 3498 and says that the starting values computed for the
{opt efa()} loadings cannot be used, even if the model is identified. If you know the items' reliabilities,
fix both variances at them, for example with {cmd:var(G@.8)} and {cmd:var(H@.8)}. This adds two restrictions, so the fit
depends on the values.

{p 4 4 2}
{bf:Groups.} {opt invariance()} refuses a loading fixed at 1, so {cmd:G} cannot be used with groups in this version. An
outcome without {cmd:G} can: write the paths as above without {cmd:@1}, and specify {cmd:metric(unitvariance)}.


{marker rescov}{...}
{title:Residual covariances among indicators}

{p 4 4 2}
{bf:Syntax.} Write a covariance between two indicators' residuals as
{cmd:sem} does, {cmd:cov(e.}{it:y1}{cmd:*e.}{it:y2}{cmd:)}, as a
{it:sem_option}:

{p 8 8 2}
{cmd:dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4)}

{p 4 4 2}
The covariance is of the residuals of the two indicators' latent responses,
each of which has unit variance. It is a free parameter. {cmd:cov(e.y2*e.y1)}
is the same parameter as {cmd:cov(e.y1*e.y2)}; the table and {cmd:e(b)} name
it with the indicator that comes first in {cmd:e(indicators)} first. Several
pairs may be written in one {cmd:cov()}, as in {cmd:cov(e.y1*e.y4 e.y2*e.y5)}.

{p 4 4 2}
{bf:Fixed values.} {cmd:cov(e.y1*e.y4@}{it:v}{cmd:)} fixes the covariance at
{it:v}, a number other than 0. It is shown as its value followed by
{cmd:(constrained)}, with no standard error and a row in {cmd:e(Cns)}, and it
is not an estimated parameter. {cmd:cov(e.y1*e.y4@0)} is not a parameter at
all: the model is the same as one that does not mention the pair.

{p 4 4 2}
{bf:What is refused, with rc 198.} Each has its own message:

{p2colset 8 12 12 2}{...}
{p2col:o}more than one group, that is, with {opt group()}: "residual
covariances among indicators are not available with more than one group in
this version. No model was fitted.";{p_end}
{p2col:o}a residual covariance tied to another parameter, as in
{cmd:cov(e.y1*e.y2@c e.y3*e.y4@c)}: "a constraint ties several parameters
together (for example a shared @name). dwlsmv accepts only constraints that
fix one parameter at a value." This is the rule for every constraint;{p_end}
{p2col:o}a covariance of an indicator's residual with a factor, such as
{cmd:cov(e.y1*e.F2)}, which {cmd:sem} accepts: "a covariance between an
indicator's residual and a factor (...) is not supported by dwlsmv."{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:Identification.} The identification check that runs on every fit applies
to residual covariances. A pattern of residual covariances that leaves the
model not identified is refused with rc 3498, with a message listing the
parameters that trade off against one another. The check is a diagnostic at
trial values, not a proof.

{p 4 4 2}
{bf:Standardized estimates.} {opt standardized} shows a residual covariance
as the residual correlation, theta_jk / sqrt(theta_jj theta_kk), where the
residual variances theta_jj and theta_kk are 1 - (Lambda Phi Lambda')_jj,
under the same row name. A fixed residual covariance is shown standardized
too, with a standard error. The row and its standard error are missing when
either residual variance is zero or negative. Every other standardized value
is the same as it would be without the residual covariance. Values and
standard errors agree with lavaan 0.7.2's {cmd:std.all} on two models.

{p 4 4 2}
{bf:Residuals.} At the solution, the fitted correlation of a pair with a free
residual covariance equals its sample polychoric correlation, so its residual
is zero up to rounding. {cmd:dwlsmv} does not drop such a pair: it stays in
{cmd:e(Resid)} and {cmd:e(Nresid)} with its near-zero value, and it enters
SRMR with the divisor unchanged. See {help dwlsmv##residuals:Residuals}.

{p 4 4 2}
{bf:Fit indices.} Each free residual covariance takes one degree of freedom,
and the baseline model for CFI and TLI does not change. T3 and its degrees of
freedom agree with lavaan's scaled statistic on the seven models compared.
RMSEA, CFI, TLI and SRMR with a free residual covariance agree with lavaan
0.7.2's scaled values on three models.

{p 4 4 2}
{bf:Comparing models with {cmd:difftest}.} A model with a residual covariance
free and the same model without it, or with it fixed at a value, are nested,
and {helpb difftest} tests the difference as for any nested pair of
single-group models; a pair absent from one model is read as fixed at 0
there. A pair free in the restricted model and fixed in the other, or two
models that free different pairs with the same number of parameters, are
refused with rc 3498.

{p 4 4 2}
{bf:Marker-metric recovery.} A residual covariance does not depend on a
factor's scale. When {help dwlsmv##recovery:recovery} restarts a marker-metric
fit, the residual covariances are carried over unchanged and do not make a
model ineligible.


{marker mi}{...}
{title:Modification indices}

{p 4 4 2}
{opt mindices} asks, for each parameter that is not in the model, what adding
it alone would do. The fit itself does not change. For example, with the
covariance of two factors left out:

{p 8 8 2}
{cmd:dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(F1*F2@0) mindices}

{p 4 4 2}
{bf:What is shown.} After the coefficient table, one section per kind of
parameter, the largest index first:

{p2colset 8 16 16 2}{...}
{p2col:RS}the modification index, a robust score test of the one parameter with
1 degree of freedom. It uses the full estimated covariance matrix of the
thresholds and correlations, with a correction computed for each parameter;{p_end}
{p2col:p}its p-value from a chi-squared distribution with 1 degree of
freedom;{p_end}
{p2col:EPC}the expected parameter change, an approximation to the estimate the
parameter would have if it were added;{p_end}
{p2col:sEPC}the EPC standardized with the fitted model's variances: a loading by
the factor's standard deviation, a path by those of both factors, a factor
covariance divided by the square root of the product of the two variance parameters
(disturbance variances for endogenous factors), and a residual covariance as a
residual correlation.{p_end}
{p2colreset}{...}

{p 4 4 2}
EPC and sEPC are first-order approximations, not a refit's values. In the
example, the EPC of {cmd:cov(F1,F2)} is 0.2373, and its estimate when added is
0.2342.

{p 4 4 2}
{bf:Which parameters are candidates.} Parameters absent from the model or fixed
at 0, of four kinds: a loading, a path between two factors, a covariance between
two factors or their disturbances, and a residual covariance between two
indicators. A path must not close a cycle with the paths in the model. A path or
factor covariance is a candidate only if the model with it added has no
covariance between an exogenous and an endogenous factor, which {cmd:sem}
refuses; so in a confirmatory model without a covariate in which every factor
covariance is free, no path is a candidate. Never candidates: a parameter fixed
at a value other than 0 (a marker loading included), a variance, a threshold and
an effect of the covariate.

{p 4 4 2}
{bf:Parameters that are not identified.} A candidate has no index if the model
with it added fails a numerical rank check at the estimates; a line under the
table counts such candidates. Passing the check does not prove that a parameter
is identified.

{p 4 4 2}
{bf:Candidates that cannot be told apart.} Different parameters can have the same
effect on the fitted correlations, to first order, and then they have the same
index. In the example, {cmd:F1 <- F2}, {cmd:F2 <- F1} and {cmd:cov(F1,F2)} all have
RS = 506.698. Likewise, with two freely correlated factors and no cross-loadings, a
cross-loading of an indicator of a factor that has three indicators ties with the
residual covariance of the other two. The index cannot choose among such candidates,
and they cannot be added together.

{p 4 4 2}
{bf:How to use them.} Modification indices are exploratory. Asparouhov and
Muthén (2010) write that their use, even for unscaled chi-squared statistics, "should
be limited to an exploratory phase in the model building rather than used as evidence for model
fit". There are three separate reasons for caution. With many candidates, some
indices exceed the cutoff by chance. How well the chi-squared distribution
describes RS in small samples is not established. And a parameter added because
its index is large was chosen from the data, so testing it on the same data, with
{helpb difftest} or otherwise, is not confirmatory.

{p 4 4 2}
{bf:Choosing what is displayed.} {cmd:minchi2(0)} shows every candidate that has an
RS. {cmd:dwlsmv, minchi2(}{it:#}{cmd:)} redisplays the table with another cutoff,
without refitting.

{p 4 4 2}
{bf:Low degrees of freedom.} With 0 degrees of freedom no parameter can be added;
one line replaces the table, and every statistic in {cmd:e(MI)} is missing. With
1 degree of freedom every index equals T3, and a line says so; the EPCs still
differ.

{p 4 4 2}
{bf:Repaired pairs and pairs at the bound.} The residual covariance of a pair with
one empty cell repaired, or held at the bound under {opt keepbound}, has an EPC but
no RS or p. For a repaired pair, in two simulated designs with exactly one such pair,
that RS rejected a true model in 13.9% and 11.6% of samples at the nominal 5% level. A candidate
equivalent to that residual covariance still shows the RS withheld here. Every other
index also uses the pair's correlation and its entries of the estimated covariance
matrix. The lines under the table name the pairs.

{p 4 4 2}
{bf:With a covariate}, see {help dwlsmv##covariates:Covariates}.

{p 4 4 2}
{bf:When there are none.} See {help dwlsmv##options:Options} for what is refused. A
fit that did not converge has no modification indices, and a note says so.

{p 4 4 2}
{bf:Comparison with lavaan.} The values differ from those of lavaan's
{cmd:modindices()}, which under WLSMV reports an index that does not use the
covariance matrix of the thresholds and correlations and is not corrected. That
index is not shown here. The statistic comparable to RS is {cmd:X2.scaled} from
{cmd:lavTestScore(fit, add = }{it:...}{cmd:, univariate = TRUE)}, with one parameter
added per call. At the same estimates RS is {cmd:X2.scaled} times N/(N-1), and EPC is
lavaan's EPC times N/(N-1), apart from differences due to where lavaan's optimizer
stopped. This was checked against lavaan 0.7.3 for models without a covariate.

{p 4 4 2}
{bf:Comparison with Mplus.} Asparouhov and Muthén (2010) describe the indices of
Mplus Version 6 for scaled tests as the approximate change in the fit function times
one constant, that of the model's own test. RS has a correction for each parameter,
so the two need not agree. They have not been compared.


{marker categories}{...}
{title:Categories and indicator order}

{p 4 4 2}
{bf:Category recoding.} For each indicator, the distinct values observed in
the estimation sample are sorted and recoded to 0, 1, ..., K-1, where K is the
number of distinct observed values. Codes 1, 2, 4 become 0, 1, 2. Value labels
are not read, and a gap in the codes is not treated as an empty category.

{p 4 4 2}
{bf:Indicator order} is {cmd:sem}'s {cmd:e(oyvars)}: observed indicators in
order of first appearance in the paths as written, not dataset order. A
cross-loaded indicator keeps its first position, and a factor whose paths are
split across pieces is not regrouped. This order fixes the positional labels
{cmd:y}{it:j} in first-stage messages, the threshold block of {cmd:e(b)}, and
{cmd:e(indicators)}.


{marker invariance}{...}
{title:Measurement invariance across groups}

{p 4 4 2}
With {opth group(varname)} and {opt invariance(level)}, {cmd:dwlsmv} fits the
same model in every group, with the equalities across groups that the level
sets. Groups are ordered by the value of {it:varname}; the first (lowest
value) is the reference group. In the reference group every factor has
variance 1 and mean 0, every indicator's latent response has intercept 0 and
scale 1, and nothing else is fixed.

{p 4 4 2}
What each level makes equal, and what the groups after the first then
estimate:

{p2colset 8 24 26 2}{...}
{p2col:{cmd:configural}}nothing is equal. Factor variances 1 and means 0 in
every group.{p_end}
{p2col:{cmd:thresholds}}thresholds equal. Each indicator's latent response
may shift (every item) and change scale (items with three or more
categories). Factor variances 1 and means 0.{p_end}
{p2col:{cmd:metric}}thresholds and loadings equal. Latent-response shifts and
scales for every item; a factor's variance is estimated if it has an
indicator with three or more categories, else fixed at 1. Means 0.{p_end}
{p2col:{cmd:scalar}}thresholds and loadings equal; no latent-response shifts.
Latent-response scales, factor variances and factor means are
estimated.{p_end}
{p2colreset}{...}

{p 4 4 2}
These are the levels of Wu and Estabrook's identification for ordinal
indicators, as {cmd:dwlsmv} generates them; they are not {cmd:sem}'s
{cmd:ginvariant()} classes. Each command fits one level; fit the levels you
need as separate commands and store each with {helpb estimates store}.

{p 4 4 2}
{bf:Comparing levels.} Each level reports its own T3 test of fit. The
difference between two T3 statistics is not a valid test of the difference
between two levels. To test one level against another, use {helpb difftest},
which also states the conditions under which its check of the refit has been
validated for multiple-group models.

{p 4 4 2}
{bf:Requirements.} {cmd:metric(unitvariance)} must be specified, and no
loading may be fixed at 1. The model must be the same in every group: a path
written for some groups only, or fixed in one group and free in another, is
refused. What else is not available with {cmd:invariance()} is under
{help dwlsmv##notavailable:Not available in this version}.

{p 4 4 2}
{bf:Categories.} At every level past {cmd:configural} each indicator's
thresholds are equal across groups, so each indicator must take the same
values in every group. If an indicator has a different number of categories,
or the same number but different values (for example 1, 2, 3 in one group
and 1, 2, 4 in another), {cmd:dwlsmv} lists each such indicator and its
values by group and fits nothing. {cmd:invariance(configural)} is not
affected.

{p 4 4 2}
{bf:Scalar invariance with only binary indicators.} {cmd:invariance(scalar)}
is refused when any factor has only binary indicators; this is checked from
the model and the category counts before anything is estimated. For a factor
with only binary indicators, the scalar model is not identified when the
items are equally difficult (thresholds proportional to loadings). Near this
point, studies on generated data found substantial standard-error inflation,
even in fits that converged. A rule to tell safe data from harmful data
before fitting was studied, but no single value could yet be chosen by a
pre-specified procedure, so this version refuses rather than apply an
arbitrary one; this may change in a later version. {cmd:configural},
{cmd:thresholds} and {cmd:metric} are not affected, nor is {cmd:scalar} when
every factor has an indicator with three or more categories.

{p 4 4 2}
{bf:Levels with the same degrees of freedom.} When a level has as many
degrees of freedom as the level before it, the notes say so. When every
factor has at most one indicator with three or more categories, the metric
level is equivalent to the thresholds level and adds no testable restriction,
and the note says that. In other such cases the note says only that the
degrees of freedom are equal: equal degrees of freedom alone do not make two
models equivalent.

{p 4 4 2}
{bf:Notes with groups.} Notes are printed group by group, on each group's own
estimates and scale. The other diagnostic notes and the category counts are
not printed with groups in this version; see {help dwlsmv##output:Output}.


{marker efa}{...}
{title:Exploratory factor analysis}

{pstd}
{cmd:dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)} fits a two-factor exploratory factor
analysis of six ordinal indicators. The factor names are up to the user
({cmd:F1} and {cmd:F2} are used here as examples); the block
{cmd:(F1 F2 -> y1-y6)} says that both factors load on all six indicators, and
{cmd:efa(F1 F2)} marks the block as exploratory. It is the counterpart of
Mplus's {cmd:F1-F2 BY y1-y6 (*1)}.

{pstd}
{it:What is fitted.} The factors' variances are fixed at 1, and enough loadings
are fixed at 0 to identify the model; that solution is then rotated. The
rotation does not change the model-implied correlations, so the test
statistic, its degrees of freedom and the fit indices are those of the
unrotated fit, and do not depend on the rotation.

{pstd}
{it:The rotation.} Oblique geomin, with no row normalization (no Kaiser weighting),
like Mplus with {cmd:ROWSTANDARDIZATION = CORRELATION}. The criterion
uses a small constant epsilon, by default .0001 with two factors, .001 with
three and .01 with four or more, as Mplus does; lavaan uses .001 throughout,
so its loadings differ slightly from dwlsmv's with two or with four or more
factors unless you set {cmd:epsilon(.001)}. The rotation is run from 30
starting points (see {opt rstarts()}), and the best converged result is
reported.

{pstd}
The starting points are a fixed set, not random draws: the same data give the
same rotated solution every time, and {cmd:set seed} has no effect on it.
dwlsmv never uses or changes the random-number state. A larger
{opt rstarts()} keeps the first 30 starts and adds more, so it can only find
an equal or better solution.

{marker efaorder}{...}
{pstd}
{it:Sign and order.} A rotation determines the factors only up to their signs
and order. dwlsmv reverses any factor whose loadings sum to a negative number
(a sum of exactly zero is left as it is), then orders the factors by where their
largest loadings fall in the indicator list, as lavaan does: for each factor it
takes the mean position of the indicators whose loading is at least 0.8 times the
factor's largest absolute loading, and puts the factor with the smaller mean first.
List the indicators in the order you expect the factors, and the factors come out in
that order. The names in {opt efa()} are attached to the factors in that final order.

{pstd}
{it:Ties in the order.} The order is fully determined. If two factors have exactly
the same mean position, dwlsmv decides by further rules, each used only when the
previous one does not separate them: the factor with the larger sum of squared
loadings first; then the factor with the larger loading at the first indicator
where their loadings differ; then, if their loadings are identical, the order that
gives the larger factor correlations, compared along the lower triangle row by row.
Factors that even this does not separate have the same loadings and correlations.
In a model with nothing outside the block, their order then changes no estimate. With
factors outside the block, it decides which name carries which path or covariance, so
one more rule applies. It compares the two factors' paths to or from the factors
outside the block, and then, if the paths do not separate them, their covariances with
those factors. The factor with the larger value comes first
(see {help dwlsmv##esemorder:Order of the blocks}). Whenever the first rule ties, the
output names the two factors and the rule that decided or, if their loadings and
correlations are identical, says so. The order never depends on
which starting point of the rotation was reported. Reordering the factors reorders the
rows and columns of the loadings, the factor correlations and {cmd:e(V)}, and the
paths and covariances with factors outside the block, accordingly
and changes nothing else.

{pstd}
{it:Scree plot.} After {cmd:efa()}, {cmd:e(Ev)} holds the eigenvalues of the
polychoric (or tetrachoric) correlation matrix of the indicators, largest first,
and {cmd:e(properties)} includes {cmd:eigen}, so Stata's {helpb screeplot} plots
them: type {cmd:screeplot} after the fit. They are not printed. They come from the
correlation matrix alone, so they are the same for any number of factors and do not
depend on the rotation. The matrix is estimated pair by pair and need not be
positive definite, so an eigenvalue can be negative; none is clipped. The plot is
a picture to look at when choosing the number of factors; dwlsmv applies no rule
to it. To see the fit and the rotated diagnostics for several numbers of factors side by side,
see {helpb efacompare}.

{pstd}
{it:What is reported.} The rotated loadings and the factor correlations, the test
statistic and the fit indices. The thresholds are stored but not displayed unless
you give {opt thresholds}. Standard errors and intervals are displayed with
{opt se} and {opt ci}. The covariance of the rotated estimates is stored in
{cmd:e(V)}, so {cmd:test} and {cmd:lincom} can be used after an EFA; see
{help dwlsmv##efase:Remarks on rotated standard errors} for what those results
mean. When the rotation finds more than one distinct solution among its starts,
the output says how many, and how many starts reached the reported one.

{pstd}
If the covariance cannot be computed, because the unrotated fit did not converge
or is inadmissible, because the unrotated model's weighted Jacobian is rank
deficient (smallest to largest singular value below 1e-8), or because the geomin
criterion has a degenerate critical point at the solution, the rotated estimates
are shown without standard errors and {cmd:e(V)} is not stored. A line under the
header says so, the reason is the last thing printed, and column {cmd:nose} of
{cmd:e(rot)} holds its code (see {help dwlsmv##results:Stored results}). The reason
is in error colour when the estimates themselves are in question, and in
normal text when only the standard errors are affected. A further reason, code 6
({it:chart}), is described under {help dwlsmv##esemident:Identification} in the
next section; it applies to every {opt efa()} fit. The test statistic and the
fit indices are still reported, except when the unrotated fit did not converge:
then, as for any fit that does not converge, no inference is reported (see
{help dwlsmv##unconverged:A fit that does not converge}).

{pstd}
{it:When the rotation does not converge.} If none of the starting points
converges, dwlsmv stops with an error and posts nothing. This usually means
more factors than the data support, often with an unrotated fit that is
inadmissible (an indicator's communality above 1): try fewer factors.

{pstd}
{it:Degrees of freedom.} With p indicators and m factors the model has
p(p-1)/2 - (pm - m(m-1)/2) degrees of freedom. A model with negative degrees
of freedom is refused. With zero, it fits exactly: the test is not informative,
and the fit indices are shown as missing.

{marker efase}{...}
{pstd}
{it:Remarks on rotated standard errors.} What is and is not established.

{pstd}
{it:What is computed.} The covariance of the rotated loadings and factor
correlations is obtained from the covariance of the unrotated estimates by the
delta method, evaluated at the rotated solution that dwlsmv reports. It is a
local first-order approximation, and it is conditional on that solution: the
rotation is not re-run for each sample, and the covariance does not describe the
variation of the rotation itself. Rotation does not change the thresholds, T3 or
the fit indices; their standard errors and test results are those of the
unrotated fit, and the cautions here do not apply to them.

{pstd}
{it:How good the approximation is.} Its accuracy depends on how far a loading is
from zero, measured against the square root of the geomin epsilon (.01 at the
default with two factors, about .032 with three), and on the sample size. Loadings
near zero are where the approximation is least accurate. Beyond this, no rule is
established for deciding which standard errors can be trusted: dwlsmv does not
flag any loading and applies no cutoff.

{pstd}
{it:What simulation showed.} In a study of two- and three-factor models at N = 500 and
N = 2000, for loadings and factor correlations that are clearly nonzero, intervals from
these standard errors performed close to nominal. For loadings
near zero, treat standard errors and intervals as approximate, with coverage
sometimes well below nominal (79% to 91% for some small loadings). The size of the
shortfall in the tested cases does not carry over to other models. See
{help dwlsmv##simefa:Simulation evidence}.

{pstd}
{it:Several minima.} Geomin rotation can have more than one local minimum. When
the starts reach more than one, the output says how many, and
columns {cmd:minima}, {cmd:atbest} and {cmd:gap} of {cmd:e(rot)} hold the same
facts. dwlsmv reports the one with the lowest criterion value. When minima are
near-tied (their criterion values are almost equal), which one is reported can depend
on the platform. The standard errors
are conditional on the reported solution: another
minimum, when it exists, has its own standard errors, which can differ from those
reported. Whether having several minima goes with poorer coverage has not been
studied.

{pstd}
What cannot be combined with {opt efa()} is under
{help dwlsmv##notavailable:Not available in this version}.

{pstd}
{it:Available, and described in the next section:} several blocks, other factors,
paths and residual covariances, each under conditions, and {opt standardized} (see
{help dwlsmv##esemstd:Standardized estimates of an ESEM fit}).

{marker esem}{...}
{title:Exploratory blocks with other factors}

{pstd}
An {opt efa()} block can sit in a larger model, with other factors measured by
their own indicators, with other {opt efa()} blocks, with paths and covariances
between them, and with residual covariances. This is exploratory structural
equation modeling (ESEM; Asparouhov and Muthén 2009).

{marker esemexample}{...}
{pstd}
{bf:A worked example: one block predicts another.} The data,
{cmd:dwlsmv_example_mb.dta}, are simulated: {cmd:y1}-{cmd:y6} measure
{cmd:F1} and {cmd:F2}, {cmd:y7}-{cmd:y12} measure {cmd:F3} and {cmd:F4}, and the
first two factors predict the other two (see
{help dwlsmv##esemrun:Examples} to run it):

{phang2}
{cmd:dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4)}

{pstd}
The output shows each block's loadings, the factor correlation of {cmd:b1}
and the disturbance correlation of {cmd:b2}, then the four paths under
"Parameters outside the blocks". The disturbance correlation, .347, is what
{cmd:F3} and {cmd:F4} share beyond {cmd:F1} and {cmd:F2}; their total
covariance, .492, and total variances, 1.226 and 1.130, are in {cmd:e(Phi_b2)}.
Mplus gives the same estimates and standard errors to three decimals; its input and
the two sets of results are under
{help dwlsmv##comparisonesem:Comparison with lavaan and Mplus}.

{pstd}
A block can also stand beside a factor that is not exploratory. For example,

{phang2}
{cmd:dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)}

{pstd}
fits a two-factor exploratory block on {cmd:y1}-{cmd:y6} and a factor {cmd:G}
measured by {cmd:y7}-{cmd:y9} and predicted by both block factors. Factors not
named in any {opt efa()} are called outside factors below, and their indicators
outside indicators. {opt metric()} applies to the outside factors only.

{pstd}
{it:Exogenous and predicted blocks.} A block is {it:exogenous} when nothing
predicts its factors: they can predict other factors and covary with exogenous
ones. A block is {it:predicted} when another block or an outside factor has
paths into it, as {cmd:F3} and {cmd:F4} have in the worked example above. The
factors of an exogenous block have variance 1. Those of a predicted block have
{it:disturbance} variance 1, so their total variances are usually larger; see
{help dwlsmv##esempred:A predicted block}.

{pstd}
{it:What is fitted.} The model is fitted with enough of each block's loadings
fixed at 0 to identify it: the k-th factor of a block is fixed at 0 on the first k-1
indicators of the block, in the order of the indicator list. The rotation then
transforms every parameter that involves a block factor together: the block's
loadings, the factor correlations within the block (the disturbance correlations
of a predicted block), and the block's paths to and from, and covariances with,
factors outside it. The fitted correlations do not change, so
the test statistic, its degrees of freedom and the fit indices are those of the
unrotated fit. Parameters that do not involve a block factor (the outside
loadings, paths among outside factors, residual covariances, thresholds) are
not changed by the rotation. Reversing or reordering a block factor (see
{help dwlsmv##efaorder:Sign and order}) reverses or reorders its paths and
covariances with factors outside the block as well.

{marker esemcond}{...}
{pstd}
{it:Conditions for an ESEM fit.} A rotation can change a block's parameters
only in ways that keep the model the same. So a restriction involving a block
is accepted only when every rotation of the block keeps it. That holds exactly
when each restriction applies to all of the block's factors at once and sets
them to 0. In practice:

{p2colset 8 12 12 2}{...}
{p2col:o}each indicator loads on every factor of a block or on none;{p_end}
{p2col:o}each outside factor is predicted by every factor of a block or by none,
and predicts every factor of a block or none;{p_end}
{p2col:o}each outside factor covaries with every factor of a block or with none.
{cmd:sem} frees the covariances among exogenous factors by default, so an
exogenous outside factor covaries with an exogenous block unless you fix all those
covariances at 0;{p_end}
{p2col:o}between two blocks, paths run from every factor of one to every factor
of the other, or there are none; and the two blocks covary through every pair of their
factors or through none (see {help dwlsmv##esemmb:Several blocks});{p_end}
{p2col:o}there are no paths between the factors of one block;{p_end}
{p2col:o}a parameter involving a block is free or fixed at 0, never fixed at
another value or tied to another parameter by a constraint.{p_end}
{p2colreset}{...}

{pstd}
Within these conditions the following are accepted:

{p2colset 8 12 12 2}{...}
{p2col:o}outside factors measured by outside indicators, with any paths and
covariances among themselves;{p_end}
{p2col:o}paths from a block to an outside factor or to another block, paths from
an outside factor to a block, and chains of these;{p_end}
{p2col:o}covariances of an exogenous block with an exogenous outside factor or
with another exogenous block, and covariances between the disturbances of two
predicted blocks, or of a predicted block and a predicted outside factor;{p_end}
{p2col:o}an indicator of an exogenous block that also loads on an outside factor (a
shared indicator). Its loading on the outside factor is not changed by the
rotation, and its rotated loadings on the block factors are its loadings given
the outside factor;{p_end}
{p2col:o}an indicator of two blocks: list it in the paths of both;{p_end}
{p2col:o}residual covariances between any two indicators, in one block, in two,
or outside
(see {help dwlsmv##rescov:Residual covariances among indicators});{p_end}
{p2col:o}{opt metric(marker)} or {opt metric(unitvariance)} for the outside
factors, and {opt se} and {opt ci}.{p_end}
{p2colreset}{...}

{pstd}
{it:What is refused.} A specification outside these conditions is refused with rc 198 before
anything is fitted; the message names the factors, indicator, blocks or parameter and gives the
reason. Also refused with rc 198, unless stated otherwise:

{p2colset 8 12 12 2}{...}
{p2col:o}an indicator of a predicted block that also loads on an outside factor;{p_end}
{p2col:o}paths and disturbance covariances together, between the same two predicted blocks or
between a predicted block and an outside factor it predicts: declare the paths or the
covariances, not both;{p_end}
{p2col:o}a constraint on the covariances among a block's factors, 0 included;{p_end}
{p2col:o}a factor named in two blocks;{p_end}
{p2col:o}a block with fewer indicators than factors (as many as factors is accepted). A model with
more factors than indicators in all is refused by {cmd:sem} itself (rc 503);{p_end}
{p2col:o}a model with negative degrees of freedom;{p_end}
{p2col:o}blocks that predict each other in a loop (rc 3498).{p_end}
{p2colreset}{...}

{pstd}
{cmd:sem} itself refuses (rc 498) a path from an exogenous block together with a covariance
between the block and the same factor or block, and any covariance of an exogenous factor
with a disturbance.

{pstd}
What cannot be combined with an ESEM fit is under
{help dwlsmv##notavailable:Not available in this version}.

{marker esemmb}{...}
{pstd}
{bf:Several blocks.} Give {opt efa()} once for each block. The blocks are numbered
{cmd:b1}, {cmd:b2}, ... in the order of the {opt efa()} options, and the output
and the stored results use these names. {bf:Reordering the options renumbers}
{bf:every result whose name ends in _b}{it:k}, and the rows of {cmd:e(rot)} and
{cmd:e(crit)}.

{pstd}
{it:Relations between blocks.} Two exogenous blocks covary by default, as
exogenous factors do in {cmd:sem}. For uncorrelated blocks, fix every
covariance between them at 0:

{phang2}
{cmd:dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4) cov(F1*F3@0 F1*F4@0 F2*F3@0 F2*F4@0)}

{pstd}
Two predicted blocks have no covariance between their disturbances unless you
write all of them, as in
{cmd:cov(e.F3*e.F5 e.F3*e.F6 e.F4*e.F5 e.F4*e.F6)}.

{pstd}
{it:Each block is rotated on its own.} The criterion of a block reads that block's
loadings and factor correlations only, with the block's own epsilon and its own
{opt rstarts()} starts. An indicator of two blocks enters each block's criterion
with its loadings on that block. The standard errors are not computed block by
block: the estimates of different blocks are correlated, and {cmd:e(V)} holds
their joint covariance. So it is withheld for every block when it cannot be
computed for one of them; the output names that block.

{pstd}
{it:Several minima.} The minima, the number of starts at the reported one and the gap to the
next are given for each block. A joint count, the product over blocks, would not show which
block is unstable. When minima are near-tied, which one is reported can depend on the platform.

{pstd}
{it:A block with one factor} has nothing to rotate. Its entries in the columns {cmd:minima},
{cmd:atbest} and {cmd:gap} of {cmd:e(rot)} carry no information.

{marker esemorder}{...}
{pstd}
{it:Order of the blocks.} The order of the {opt efa()} options numbers the blocks; it changes no
fit and no factor's sign. It matters otherwise only when two factors of a block tie exactly on
every rule that reads the block's own loadings and correlations (see
{help dwlsmv##efaorder:Ties in the order}). The last rule then reads the block's paths and
covariances with the outside factors and with the blocks declared {it:before} it, so the order
of a later block's factors depends on the order of the {opt efa()} options and on that of the
factors inside each earlier {opt efa()}.

{marker esempred}{...}
{pstd}
{bf:A predicted block.} {it:Scale.} The disturbance variances of its factors are
fixed at 1, as {cmd:metric(unitvariance)} does for any predicted factor. The rotated
loadings and paths are in that scale. The output shows the block's
{it:disturbance correlations} under its loadings, where an exogenous block has
its factor correlations: what the predictors leave unexplained, not the
correlations of the factors themselves. They are stored in
{cmd:e(Psi_b}{it:k}{cmd:)}, and in {cmd:e(b)} as {cmd:/cov(e.F3,e.F4)}. The
total variances and covariances of the factors, derived from the whole model,
are in {cmd:e(Phi_b}{it:k}{cmd:)}; they have no standard errors and are not
printed. For loadings in units of the factors' total standard deviations, use
{opt standardized}.

{pstd}
The disturbance correlations within a predicted block are set by the rotation and
need no line in the command: {cmd:dwlsmv} frees them, although {cmd:sem} by
default fixes them at 0.

{pstd}
{it:Tests of the paths into a block.} "Block 1 does not predict block 2" is one
hypothesis about all the paths, for example
{cmd:test [F3]F1 [F3]F2 [F4]F1 [F4]F2}. A single path depends on the rotation of both
blocks.

{marker esemident}{...}
{pstd}
{it:Identification.} An ESEM fit is identified locally up to rotation: near the
solution, models with the same fitted correlations differ only by a rotation of
each block. A block of m factors has loadings that are unique up to rotation when at least 2m+1
of its indicators load on block factors only and the loading matrix of those indicators meets the
Anderson-Rubin rank condition. Once two exogenous blocks are fixed, the covariances between them are
determined when each block has at least m indicators that load on it alone and
whose loadings on it have full column rank. These are statements about the blocks: that the
whole model is unique has not been established, and {cmd:dwlsmv} does not evaluate these
conditions. {cmd:e(rot)} reports how many starting points reached the best minimum. That is
evidence the minimum was found, not proof.

{pstd}
After every {opt efa()} fit, {cmd:dwlsmv} checks whether the zeros that identify the unrotated
model fell on a point where they do not identify it. That is so when both the model's weighted
Jacobian and the m x m matrix of the unrotated loadings of the first m indicators of a block are
rank deficient (smallest to largest singular value below 1e-8). Then the estimates, the test
statistic and the fit indices are posted, {cmd:e(V)} is withheld, {cmd:nose} in the block's row of
{cmd:e(rot)} is 6, and a note names those indicators. The note does not say that the model is
unidentified or that the estimates are wrong; listing the indicators in another order changes
the zeros.

{marker esemrot}{...}
{pstd}
{it:What the rotation reads.} The rotation criterion reads each block
indicator's raw loadings on the block factors: the loadings of the fitted
model, in which the indicators' latent responses and the block factors (for a
predicted block, their disturbances) have
unit variance. A shared indicator enters with its block loadings only; its
loading on the outside factor is not part of the criterion. lavaan's
{cmd:efa()} blocks do the same with {cmd:rotation.args = list(std.ov = FALSE)}.
lavaan's default ({cmd:std.ov = TRUE}) rescales those rows first, and for shared
indicators or a predicted block it can give different rotated loadings; otherwise the two
agree. The models compared are under
{help dwlsmv##comparisonesem:Comparison with lavaan and Mplus}.

{marker esempath}{...}
{pstd}
{it:A path or a covariance?} Two declarations can describe the same model, as
{cmd:(G <- F1 F2)} and {cmd:cov(F1*G F2*G)} do with one outside factor {cmd:G}. The fitted
correlations, the test statistic and the fit indices are then the same. If the block is
exogenous under both, as here, its rotated loadings are the same too, and only what is posted
differs: the paths and {cmd:G}'s disturbance variance, or the covariances.

{pstd}
If the path makes a block {it:predicted}, its rotated loadings can change as well. The factors of a
predicted block are scaled by their disturbance variances, fixed at 1, and not by their total
variances, so the criterion sees different loadings. The size of the difference has not been
studied over a range of models. The scaling reproduces Mplus 8.10, and lavaan with
{cmd:std.ov = FALSE}, under the settings tested.

{pstd}
{it:Practical guidance (a recommendation, not a validated result).} Since the
fit cannot tell the two declarations apart, choose the one that matches the
substantive claim: a path when one block is meant to explain the other (or an
outside factor), a covariance when neither is. For two blocks, whether either choice
gives more accurate or more stable rotated loadings has not been tested.

{* C9: the E3 sentence above is confirmed by tests/unit/test_esem_pathcov.do (2026-12-11). *}{...}
{marker esemse}{...}
{pstd}
{it:Standard errors of an ESEM fit.} They are computed as with {opt efa()}
alone (see {help dwlsmv##efase:Remarks on rotated standard errors}): by the
delta method, at the rotated solution that {cmd:dwlsmv} reports, and conditional
on it. The rotation changes the paths and covariances between a block and the
factors outside it, and a shared indicator's block loadings, so their standard
errors are rotated ones too. A shared indicator's loading on the outside factor,
the outside factors' own loadings, the residual covariances and the thresholds
are not changed by the rotation.

{pstd}
{it:Not studied by simulation:} models with several blocks, a predicted block, or a
chain of blocks. For these, the formula for the standard errors was checked
numerically and the results against lavaan and Mplus, but not how often the
intervals cover the true values, nor whether the estimates are displaced.

{pstd}
{it:What simulation showed.} In a study of models with one exogenous two-factor block and
one outside factor, at N = 500 and N = 2000 and the default epsilon, the block's paths or
covariances with the outside factor and a shared indicator's loadings were examined. For
these, Wald intervals and tests from the rotated standard
errors of an ESEM fit performed close to nominal, while the rotated point
estimates were slightly displaced from the true values, by a small amount in
the parameter's units that shrank with N. The size of the displacement in the tested
cases does not carry over to other models. {cmd:lavaan} and Mplus, fitted to the same
samples in two of the cases, gave the same estimates. See
{help dwlsmv##simesem:Simulation evidence}.

{* C9: Gate G (decisions.md 2026-12-09) is the basis of "Standard errors of an ESEM fit"; Gate H qualification 1 (decisions.md 2026-12-09) is the basis of the next paragraph. *}{...}
{marker esemstd}{...}
{pstd}
{it:Standardized estimates of an ESEM fit.} {opt standardized} works with
{opt efa()}, alone or with other factors, and applies the same map as for any other
fit (see {help dwlsmv##standardized:Standardized estimates}) to the
rotated solution. The loadings and factor correlations of an exogenous block are already
standardized, so they and their standard errors are the rotated ones. The factors of a predicted
block have total variances other than 1, usually larger, so its loadings and the paths into it are rescaled; its
disturbance correlations are unchanged; and the table adds a row
{cmd:/var(e.}{it:F}{cmd:)} for each of its factors, the disturbance variance divided
by the factor's total variance. It is the unexplained share of that variance when the disturbance is
uncorrelated with the factor's predictors; with a covariance such as {cmd:cov(e.G*e.F3)} beside the path
{cmd:F3 <- G} it can exceed 1. There is no such row when every path into the block
is fixed at 0. The row is not in {cmd:e(b)}, where the disturbance
variance is fixed at 1 and not posted. The rows that involve the outside factors and the
residual covariances change too, and the table adds the {cmd:/var(e.}{it:y}{cmd:)} rows.

{pstd}
The standard errors come from the whole rotated covariance matrix by the delta method, so they
are conditional on the selected rotation, as the raw ones are. What the
{help dwlsmv##simesem:simulation} showed for the raw estimates is all that is known about them:
the standardized ones were not studied separately. The table replaces the rotated matrices and
always shows standard errors and intervals, so {opt se} and {opt ci} have no effect with it, but
{opt sort} does;
where the standard errors could not be computed, {opt standardized} is refused. How the
standardized results were checked is under
{help dwlsmv##comparisonesem:Comparison with lavaan and Mplus}.


{marker comparison}{...}
{title:Comparison with lavaan and Mplus}

{p 4 4 2}
{bf:Pairs at the bound.} lavaan 0.7.2 and Mplus 8.10 fit data that contain
polychoric pairs at the bound, with a warning, where {cmd:dwlsmv} aborts by
default. lavaan 0.7.2 caps at 0.999 and includes the pair with a
"(nearly) 1.0" warning; Mplus 8.10 includes it with a
"zero cells ... can be used to create one new variable" warning (whether Mplus
caps is unknown, as it prints three decimals). {cmd:dwlsmv} aborts because
this version establishes neither an interior estimator for such pairs nor that
truncation at the bound preserves the DWLS inference.

{p 4 4 2}
{bf:Empty-cell 2x2 tables.} For a binary pair with one empty cell the
likelihood has no interior maximum. {cmd:dwlsmv} repairs the table as lavaan
0.7.2 does by default ({cmd:zero.add = c(0.5, 0)},
{cmd:zero.keep.margins = TRUE}): 0.5 is added to the empty cell and its
diagonal partner and taken from the other two, so the margins and thresholds
are unchanged. The correlation is estimated from the repaired table; the
weight matrix is built from scores on the observed data, as in lavaan and in
Mplus 8.10, whose results agree with the same rule (on one such table all
three give 0.9656). The pair enters the fit and is listed in the notes block.
A pre-registered simulation could not show that this choice of weight matrix
is better or worse than the alternative built from the repaired table; it was
adopted because both reference programs use it. Its effect on standard errors
and T3 at small N is not established. A binary pair with two empty cells on a
diagonal (perfect association) is not repaired, and {cmd:dwlsmv} aborts; so does a repaired pair whose correlation reaches the
bound (0.999). On the one dataset compared directly (N = 40, three binary
variables), every standard error from Mplus was lavaan's times sqrt((N-1)/N),
repaired pair or not: a divisor convention, not a consequence of repair.

{p 4 4 2}
{bf:keepbound} admits only the remaining status-2 pairs, at the bound, as
lavaan does. It does not admit 2x2 tables with two empty cells on a
diagonal or other failure statuses, and its effect on standard errors and T3 is not established.

{p 4 4 2}
{bf:Metric.} {cmd:metric(marker)}, the first-listed indicator, is the default
of all three programs.

{p 4 4 2}
{bf:Standardized solutions.} Under this model's parameterization lavaan's
{cmd:std.all} equals its {cmd:std.lv} (lavaan 0.7.2, the example data, both metrics:
estimates identically, standard errors to 2.5e-12).

{marker comparisonesem}{...}
{p 4 4 2}
{bf:Exploratory blocks.} The {help dwlsmv##esemexample:worked example}, in which
one block predicts another, is fitted by

{phang2}
{cmd:dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4)}

{pstd}
The same model in Mplus:

{p 8 8 2}
{cmd:ANALYSIS: ESTIMATOR = WLSMV; PARAMETERIZATION = DELTA;}{break}
{cmd:{space 2}ROTATION = GEOMIN (OBLIQUE 0.0001);}{break}
{cmd:{space 2}ROWSTANDARDIZATION = CORRELATION;}{break}
{cmd:{space 2}RSTARTS = 30; CONVERGENCE = 0.0000001;}{break}
{cmd:MODEL:}{break}
{cmd:{space 2}F1-F2 BY y1 y2 y3 y4 y5 y6 (*1);}{break}
{cmd:{space 2}F3-F4 BY y7 y8 y9 y10 y11 y12 (*2);}{break}
{cmd:{space 2}F3 ON F1 F2;}{break}
{cmd:{space 2}F4 ON F1 F2;}

{pstd}
Estimates, with standard errors in parentheses:

{p2colset 9 38 40 2}{...}
{p2col:}{cmd:dwlsmv}{space 11}Mplus 8.10{p_end}
{p2col:{cmd:F3 <- F1}}.3565 (.0250){space 4}.3565 (.0250){p_end}
{p2col:{cmd:F3 <- F2}}.2117 (.0245){space 4}.2117 (.0245){p_end}
{p2col:{cmd:F4 <- F1}}.0825 (.0245){space 4}.0825 (.0245){p_end}
{p2col:{cmd:F4 <- F2}}.3227 (.0250){space 4}.3227 (.0250){p_end}
{p2col:correlation of {cmd:F1}, {cmd:F2}}.3565 (.0237){space 4}.3565 (.0237){p_end}
{p2col:disturbances of {cmd:F3}, {cmd:F4}}.3468 (.0227){space 4}.3468 (.0227){p_end}
{p2col:T3 (40 df)}32.525{space 11}32.531{p_end}
{p2colreset}{...}

{pstd}
All 24 rotated loadings and their standard errors also agree to three decimals.

{pstd}
{it:Other models compared.} In the six one-block reference models
used to check {cmd:dwlsmv}, one of
them with a shared indicator, Mplus 8.10's rotated solution agreed with
lavaan's with {cmd:std.ov = FALSE}. For models with two or three blocks,
{cmd:dwlsmv}'s rotated estimates and standard errors were compared directly with
those of both programs, on eight simulated datasets of 5,000 observations, one
model each, four of them with a predicted block. All agreed within the
tolerances set in advance, lavaan 0.7.3 with {cmd:std.ov = FALSE}. Neither
program accepts a separate epsilon for each block, so give {opt epsilon()} once,
as an option of the command, when you compare a model whose blocks differ in their
number of factors.

{pstd}
{it:Standardized estimates.}
On six test models (a block that predicts or covaries with outside factors,
two outside factors, binary indicators, a shared indicator, residual
covariances), the standardized values and their covariance matrix agree with
lavaan 0.7.3's {cmd:std.all} solution, fitted with the same rotation settings.
That is a check of the standardization of the rotated solution, not of the
rotation itself or of the calibration of the standard errors. On one of
them, listing the block's indicators in another order, or reverse-coding a
block indicator and an outside one, changed the standardized results only by
the matching reordering of the block's factors and change of signs.
With several blocks, predicted ones included, the standardized results were checked
against an independent calculation and numerical derivatives, not against
another program.


{marker simulation}{...}
{title:Simulation evidence for rotated estimates}

{pstd}
Two simulation studies support what this help says about the standard errors of rotated
estimates: one of models with {opt efa()} alone and one of ESEM models. This section gives
their designs and results; the conclusions are under
{help dwlsmv##efase:Remarks on rotated standard errors} and
{help dwlsmv##esemse:Standard errors of an ESEM fit}.

{marker simefa}{...}
{pstd}
{bf:Models with efa() alone}

{pstd}
{it:What was tested.} The standard errors were checked in a simulation study of
six cases: three populations, each at N = 500 and N = 2000. The populations were a
two-factor model with ten ordinal indicators of three categories, a three-factor
model with twelve ordinal indicators of three categories, and a two-factor model
with ten binary indicators, all at the default epsilon. Coverage below is over
about 4,000 samples per estimate. Nothing is claimed beyond these cases: not for
larger N, for more than three factors, for other epsilon values, or for designs
where every indicator has sizeable cross-loadings.

{pstd}
{it:What the simulation showed.}

{phang2}
{c -} Of 84 clearly nonzero loadings and factor correlations, 95% intervals from
the standard errors covered the true value in 92.6% to 97.5% of the samples. Seven
of them, which covered 92.6% to 93.8%, could not be classified as calibrated or
not by the study's rule; the others were classified as calibrated. None was
classified as miscalibrated.

{phang2}
{c -} Near zero, coverage was lower and uneven. Of 36 loadings that were exactly
zero in the population, 34 were covered in 93% or more of the samples and two
(three-factor model, N = 2000) in 88%. Of 36 loadings set at 0.5 to 6 times the
square root of epsilon, coverage ranged from 79% to 98%, and 18 were below 92.5%.
In the two-factor populations, loadings at 2, 4 and 6 times the square root of
epsilon (.02, .04 and .06) were covered in 79% to 91% of the samples, at both
N = 500 and N = 2000.

{phang2}
{c -} Four candidate measures of closeness to zero were tried as a way of saying
which standard errors to trust. None was shown to work: three were rejected and
the fourth could not be decided, so dwlsmv makes no flag, cutoff or narrowing of
the claim.

{marker simesem}{...}
{pstd}
{bf:ESEM models}

{pstd}
{it:What was tested.} The standard errors and point estimates were checked in a
simulation study of eight cases: four populations, each at N = 500 and
N = 2000, with about 4,000 samples per case. Every population had one exogenous
two-factor block with ten indicators and one outside factor {cmd:G} with three
indicators of its own, at the default epsilon, fitted in the marker metric. The
indicators were ordinal with three categories unless stated. The populations
were: (1) the block predicts {cmd:G}; (2) as (1), with every indicator binary;
(3) the block covaries with {cmd:G} instead; (4) as (1), with one block
indicator also loading on {cmd:G} (a shared indicator) and with residual
covariances within the block and between the block and {cmd:G}'s indicators.
The study decided the two paths or covariances between the block and {cmd:G}
and, in population 4, the shared indicator's three loadings: 22 estimates in
all. The block's other loadings and its factor correlation were not decided
here; for them, see the studies above. Nothing is claimed beyond these cases:
not for larger N, for more than two block factors, for more than one outside
factor, for other epsilon values, or for the unitvariance metric.

{pstd}
{it:What the simulation showed.}

{phang2}
{c -} {bf:Standard errors.} For all 22 estimates, 95% intervals from the
standard errors were classified as calibrated by the study's rule. They covered
the true value in 93.7% to 95.3% of the samples, except the shared indicator's
loading on the second block factor, whose true value is zero: 99.0% at N = 500
and 96.3% at N = 2000.

{phang2}
{c -} {bf:Point estimates.} The rotated estimates were slightly displaced from
their true values. In seven of the eight cases at least one of the paths,
covariances or shared-indicator block loadings was displaced by more than a
tenth of its sampling standard deviation, which is how the study defined a
material bias. In the units of the parameter the displacement is small: about
1% to 7% of the value at N = 500 and at most about 2.5% at N = 2000. For the
shared indicator's zero loading it was about -.015 at N = 500 and -.008 at
N = 2000, with most samples close to zero and a long tail of negative estimates.
For the path from the first block factor, the whole distribution was shifted;
the displacement was not carried by a few outlying samples.

{phang2}
{c -} {bf:Where it arises.} The fitted correlations, which the rotation does not
change, were close to centred in every case, and so was the shared indicator's
loading on {cmd:G}. The displacement arises in the rotation. Two cases, population 1
at N = 500 and population 4 at N = 2000, were examined further. Fitted
to the same samples at the same settings, {cmd:lavaan} and Mplus gave the same
estimates as {cmd:dwlsmv}, so the displacement belongs to geomin rotation, not
to this command. One hundred starting rotations found no better solution in any
sample. Rotating each sample's own solution to the true loadings, instead of by
geomin, left no material displacement in four of the five estimates examined,
so for them it lies in the orientation that geomin selects.

{marker esemeps}{...}
{phang2}
{c -} {bf:Epsilon.} The populations were built so that geomin at epsilon .0001,
the default with two factors, returns their true values. Geomin applied to the
same populations at epsilon .001 or .00001 returns slightly different values,
so a fit at another epsilon estimates a different quantity, and its distance
from the true values here is not a measure of its displacement. For the same
reason, when a population's loadings are not exactly the geomin solution at the
epsilon used, the rotated estimates are displaced at the population level as
well; these studies did not measure that. Other numbers of factors were not
studied.

{phang2}
{c -} {bf:Sample size.} The displacement was smaller at N = 2000 than at
N = 500, but for most estimates by less than the factor of 4 expected if it
shrank like 1/N. Two sample sizes do not establish a rate, and nothing is
claimed beyond N = 2000.

{* C7 rotation bias (2026-12-12): "Where it arises" and "Epsilon" rest on c7-rotation-bias/interpretation.md and eps-pop/result.md, and on c7-xprog/result.md (lavaan arm A; the Mplus claim cites its Mplus rows, not Gate D). *}{...}


{marker examples}{...}
{title:Examples}

{p 4 4 2}
The example data, {cmd:dwlsmv_example.dta}, {cmd:dwlsmv_example_mg.dta},
{cmd:dwlsmv_example_so.dta}, {cmd:dwlsmv_example_mb.dta} and
{cmd:dwlsmv_example_anxiety.dta}, are ancillary files of the package: {cmd:net install}
does not copy them. {cmd:net get dwlsmv}, with the same {cmd:from()} location used
to install, copies them into the current working directory (see {helpb net});
change to the directory where you want the files before running it:

{phang2}{cmd:. net get dwlsmv, from(}{it:location}{cmd:)}{p_end}

{p 4 4 2}
Once the files are in the working directory, click a command below to run it.
Each subsection starts with a Setup that loads its data, so the subsections can
be run in any order; within one, run the commands in the order shown.

{p 4 4 2}
{cmd:dwlsmv_example.dta} holds six ordinal indicators with three categories
({cmd:y1}-{cmd:y6}), 5,000 observations, generated from two correlated factors.
{cmd:dwlsmv_example_mg.dta} holds five indicators of one factor ({cmd:y1}-{cmd:y3}
with four categories, {cmd:y4} and {cmd:y5} binary) in two groups ({cmd:grp}),
1,200 and 2,800 observations. {cmd:dwlsmv_example_so.dta} holds twelve ordinal indicators
with four categories ({cmd:y1}-{cmd:y12}: four factors of three indicators) and a
thirteenth ({cmd:y13}), 1,000 observations. {cmd:dwlsmv_example_mb.dta} holds twelve
ordinal indicators with four categories, 5,000 observations: {cmd:y1}-{cmd:y6}
measure two factors, which predict the two factors measured by {cmd:y7}-{cmd:y12}.
{cmd:dwlsmv_example_anxiety.dta} holds 16 made-up anxiety items with four categories, 1,000
observations; it is used in {help itemscreen##anxiety:help itemscreen}.


{pstd}{bf:(a) Confirmatory models}{p_end}

{pstd}Two factors and the metric{p_end}
    {hline}
{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example.dta, clear":. use dwlsmv_example.dta, clear}{p_end}

{pstd}Two factors, F2 predicted by F1, marker metric
({help dwlsmv##metric:The metric}){p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)}{p_end}

{pstd}Standardized loadings by {cmd:nlcom}{p_end}
{phang2}{stata "nlcom _b[y2:F1]*sqrt(_b[/var(F1)])":. nlcom _b[y2:F1]*sqrt(_b[/var(F1)])}{p_end}
{phang2}{stata "nlcom _b[y5:F2]*sqrt(_b[F2:F1]^2*_b[/var(F1)] + _b[/var(e.F2)])":. nlcom _b[y5:F2]*sqrt(_b[F2:F1]^2*_b[/var(F1)] + _b[/var(e.F2)])}{p_end}

{pstd}Unit variance: var(F1) = 1 and var(e.F2) = 1{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1), metric(unitvariance)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1), metric(unitvariance)}{p_end}

{pstd}Stored results and the bound marker
({help dwlsmv##results:Stored results}){p_end}
{phang2}{stata "ereturn list":. ereturn list}{p_end}
{phang2}{stata "matrix list e(bound)":. matrix list e(bound)}{p_end}

{pstd}Random intercept: aborts (no scale for F1, F2), then the remedy{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y1@1 y2@1 y3@1 y4@1 y5@1 y6@1), cov(G*F1@0) cov(G*F2@0)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y1@1 y2@1 y3@1 y4@1 y5@1 y6@1), cov(G*F1@0) cov(G*F2@0)}{p_end}
{phang2}{cmd:. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y1@1 y2@1 y3@1 y4@1 y5@1 y6@1), cov(G*F1@0) cov(G*F2@0) metric(unitvariance)}{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (G -> y1@1 y2@1 y3@1 y4@1 y5@1 y6@1), cov(G*F1@0) cov(G*F2@0) metric(unitvariance)":(click to run)}{p_end}

{pstd}Standardized solutions{p_end}
    {hline}
{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example.dta, clear":. use dwlsmv_example.dta, clear}{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)}{p_end}

{pstd}Standardized solution of the last fit, with residual variances
({help dwlsmv##standardized:Standardized estimates}){p_end}
{phang2}{stata "dwlsmv, standardized":. dwlsmv, standardized}{p_end}

{pstd}Correlated factors, standardized at the fit{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), standardized":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), standardized}{p_end}

{pstd}Residual covariances and modification indices{p_end}
    {hline}
{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example.dta, clear":. use dwlsmv_example.dta, clear}{p_end}

{pstd}A residual covariance between two indicators
({help dwlsmv##rescov:Residual covariances among indicators}). The data were
simulated without one, so this shows the syntax only. The second command fixes
the covariance at .2 instead{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4)}{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4@.2)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4@.2)}{p_end}

{pstd}Modification indices ({help dwlsmv##mi:Modification indices}). The factor
covariance is left out on purpose, so the index for {cmd:cov(F1,F2)} is large;
the two paths between the factors have the same index. The second command shows
only the indices of at least 250, without refitting{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(F1*F2@0) mindices":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(F1*F2@0) mindices}{p_end}
{phang2}{stata "dwlsmv, minchi2(250)":. dwlsmv, minchi2(250)}{p_end}
{phang2}{stata "matrix list e(MI)":. matrix list e(MI)}{p_end}


{pstd}{bf:(b) Second-order factors}{p_end}

{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example_so.dta, clear":. use dwlsmv_example_so.dta, clear}{p_end}

{pstd}One second-order factor {cmd:G} over four factors
({help dwlsmv##secondorder:Second-order factors}). {cmd:G} is scaled by its
variance, and a note says so{p_end}
{phang2}{stata "dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F4 -> y10 y11 y12) (G -> F1 F2 F3 F4)":. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F4 -> y10 y11 y12) (G -> F1 F2 F3 F4)}{p_end}

{pstd}The standardized solution of that fit: the paths from {cmd:G} to the four
factors are the standardized second-order loadings{p_end}
{phang2}{stata "dwlsmv, standardized":. dwlsmv, standardized}{p_end}


{pstd}{bf:(c) Multiple groups and invariance}{p_end}

{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example_mg.dta, clear":. use dwlsmv_example_mg.dta, clear}{p_end}

{pstd}Configural and scalar invariance across the two groups of {cmd:grp}
({help dwlsmv##invariance:Measurement invariance across groups}), and the
difference test between them ({helpb difftest}){p_end}
{phang2}{stata "dwlsmv (F -> y1-y5), group(grp) invariance(configural) metric(unitvariance)":. dwlsmv (F -> y1-y5), group(grp) invariance(configural) metric(unitvariance)}{p_end}
{phang2}{stata "estimates store configural":. estimates store configural}{p_end}
{phang2}{stata "dwlsmv (F -> y1-y5), group(grp) invariance(scalar) metric(unitvariance)":. dwlsmv (F -> y1-y5), group(grp) invariance(scalar) metric(unitvariance)}{p_end}
{phang2}{stata "estimates store scalar":. estimates store scalar}{p_end}
{phang2}{stata "difftest configural scalar":. difftest configural scalar}{p_end}

{pstd}A table of both fits with {cmd:esttab}, if installed
({cmd:ssc install estout}): the rows fixed in both fits dropped, the fit
statistics added. {cmd:esttab} writes the first group's tag as {cmd:1.grp},
not {cmd:1bn.grp}, and {cmd:drop()} needs that form; {cmd:/:} names the
parameters outside the equations.{p_end}
{phang2}{stata "esttab configural scalar, se nostar varwidth(24) mtitles drop(y*:*.grp /:*#1.grp) stats(N T3 df_T3 p_T3)":. esttab configural scalar, se nostar varwidth(24) mtitles drop(y*:*.grp /:*#1.grp) stats(N T3 df_T3 p_T3)}{p_end}


{pstd}{bf:(d) A binary covariate}{p_end}

{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example_mg.dta, clear":. use dwlsmv_example_mg.dta, clear}{p_end}
{phang2}{stata "generate byte grp2 = (grp == 2)":. generate byte grp2 = (grp == 2)}{p_end}

{pstd}The factor regressed on an indicator of the second group, coded 0 and 1
({help dwlsmv##covariates:Covariates}){p_end}
{phang2}{stata "dwlsmv (F -> y1-y5) (F <- grp2)":. dwlsmv (F -> y1-y5) (F <- grp2)}{p_end}

{pstd}A direct effect of the covariate on one item, {cmd:y5}: a shift of its
thresholds between the groups beyond what the factor explains{p_end}
{phang2}{stata "dwlsmv (F -> y1-y5) (F <- grp2) (y5 <- grp2)":. dwlsmv (F -> y1-y5) (F <- grp2) (y5 <- grp2)}{p_end}


{pstd}{bf:(e) Exploratory factor analysis}{p_end}

{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example.dta, clear":. use dwlsmv_example.dta, clear}{p_end}

{pstd}A two-factor exploratory factor analysis with oblique geomin rotation
({help dwlsmv##efa:Exploratory factor analysis}){p_end}
{phang2}{stata "dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)":. dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)}{p_end}

{pstd}The same fit, replayed with the standard errors of the rotated loadings and
factor correlations; see
{help dwlsmv##efase:Remarks on rotated standard errors} for what they do and do
not support{p_end}
{phang2}{stata "dwlsmv, se":. dwlsmv, se}{p_end}

{pstd}A scree plot of the eigenvalues of the polychoric correlation matrix{p_end}
{phang2}{stata "screeplot":. screeplot}{p_end}

{pstd}Fit and rotation diagnostics by number of factors, side by side;
see {helpb efacompare}{p_end}
{phang2}{stata "efacompare y1-y6":. efacompare y1-y6}{p_end}


{marker esemrun}{...}
{pstd}{bf:(f) Exploratory blocks with other factors}{p_end}

{pstd}Setup{p_end}
{phang2}{stata "use dwlsmv_example_mb.dta, clear":. use dwlsmv_example_mb.dta, clear}{p_end}

{pstd}Two exploratory blocks that covary
({help dwlsmv##esemmb:Several blocks}){p_end}
{phang2}{stata "dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4)":. dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12), efa(F1 F2) efa(F3 F4)}{p_end}

{pstd}The first block predicts the second
({help dwlsmv##esemexample:the worked example};
{help dwlsmv##comparisonesem:Mplus's results}). T3 is the
same as in the fit above: the two describe the same model{p_end}
{phang2}{cmd:. dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4)}{p_end}
{phang2}{stata "dwlsmv (F1 F2 -> y1-y6) (F3 F4 -> y7-y12) (F3 F4 <- F1 F2), efa(F1 F2) efa(F3 F4)":(click to run)}{p_end}

{pstd}The hypothesis that the first block does not predict the second{p_end}
{phang2}{stata "test [F3]F1 [F3]F2 [F4]F1 [F4]F2":. test [F3]F1 [F3]F2 [F4]F1 [F4]F2}{p_end}

{pstd}The rotation results of each block, and the total variances and covariances
of the predicted factors{p_end}
{phang2}{stata "matrix list e(rot)":. matrix list e(rot)}{p_end}
{phang2}{stata "matrix list e(Phi_b2)":. matrix list e(Phi_b2)}{p_end}

{pstd}The standardized solution
({help dwlsmv##esemstd:Standardized estimates of an ESEM fit}){p_end}
{phang2}{stata "dwlsmv, standardized":. dwlsmv, standardized}{p_end}


{marker results}{...}
{title:Stored results}

{p 4 4 2}
{cmd:dwlsmv} stores the following in {cmd:e()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(rank)}}number of free parameters{p_end}
{synopt:{cmd:e(T3)}}scaled-and-shifted test statistic; not posted, nor {cmd:e(p_T3)}, the fit
indices, {cmd:e(T3_b)}, {cmd:e(df_T3_b)} or {cmd:e(V)}, for a fit that did not converge{p_end}
{synopt:{cmd:e(df_T3)}}degrees of freedom of T3{p_end}
{synopt:{cmd:e(p_T3)}}p-value of T3 (missing if df is 0){p_end}
{synopt:{cmd:e(rmsea_s)}}RMSEA from T3 (missing if df is 0){p_end}
{synopt:{cmd:e(cfi_s)}}CFI from T3 and the baseline (missing if df is 0 or
the baseline's T3 does not exceed its df){p_end}
{synopt:{cmd:e(tli_s)}}TLI, likewise; not truncated at 1{p_end}
{synopt:{cmd:e(T3_b)}}T3 of the baseline model (thresholds free, correlations
fixed at 0){p_end}
{synopt:{cmd:e(df_T3_b)}}degrees of freedom of the baseline model{p_end}
{synopt:{cmd:e(srmr)}}standardized root mean square residual; see
{help dwlsmv##residuals:Residuals}{p_end}
{synopt:{cmd:e(converged)}}1 if the reported fit converged, 0 otherwise{p_end}
{synopt:{cmd:e(iterations)}}number of iterations of the reported fit{p_end}
{synopt:{cmd:e(gamma_ratio)}}smallest/largest singular value of the sampling
covariance of the thresholds and correlations, scale-free, within its rank{p_end}
{synopt:{cmd:e(gamma_ratio_raw)}}the same ratio, raw{p_end}
{synopt:{cmd:e(gamma_rank)}}the rank it is computed within{p_end}
{synopt:{cmd:e(bread_ratio)}}smallest/largest singular value of the weighted
derivative matrix{p_end}
{p2col 5 20 24 2:}diagnostic values with no established cutoff; missing when
not evaluated{p_end}
{p2col 5 20 24 2:}With {cmd:vce(cluster)} only:{p_end}
{synopt:{cmd:e(N_clust)}}number of clusters{p_end}
{synopt:{cmd:e(N_clust_eff)}}effective number of clusters, from their sizes{p_end}
{synopt:{cmd:e(jackknife)}}1 if standard errors are by the jackknife, 0 otherwise{p_end}
{synopt:{cmd:e(df_r)}}smallest of the degrees of freedom in {cmd:e(df_b)}{p_end}
{synopt:{cmd:e(T3_unc)}}T3 without the correction for few clusters{p_end}
{synopt:{cmd:e(p_T3_unc)}}its p-value{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:dwlsmv}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:dwlsmv_estat}, the program behind {helpb estat}{p_end}
{synopt:{cmd:e(version)}}version of {cmd:dwlsmv} that produced the results{p_end}
{synopt:{cmd:e(metric)}}{cmd:marker} or {cmd:unitvariance}{p_end}
{synopt:{cmd:e(recovery)}}{cmd:none}, {cmd:recovered}, {cmd:ineligible} or
{cmd:failed}; see {help dwlsmv##recovery:recovery}{p_end}
{synopt:{cmd:e(indicators)}}indicators, in {cmd:sem}'s {cmd:e(oyvars)} order{p_end}
{synopt:{cmd:e(properties)}}{cmd:b V}; {cmd:b} for a fit that did not converge;
with {cmd:efa()}, {cmd:b V eigen} or {cmd:b eigen}{p_end}
{synopt:{cmd:e(canon)}}the model that was fitted, written out; {helpb difftest} refits from it{p_end}
{synopt:{cmd:e(keepbound)}}{cmd:keepbound} if specified{p_end}
{synopt:{cmd:e(datasignature)}}the signature of the indicators in the estimation sample, which {helpb difftest} checks{p_end}
{synopt:{cmd:e(datasignaturevars)}}the variables the signature covers{p_end}
{synopt:{cmd:e(vce)}}{cmd:cluster} with {cmd:vce(cluster)}{p_end}
{synopt:{cmd:e(vcetype)}}{cmd:Robust} with {cmd:vce(cluster)}{p_end}
{synopt:{cmd:e(clustvar)}}the cluster variable{p_end}
{synopt:{cmd:e(covariates)}}the binary covariate, for a model conditional on it; for what such a fit
posts, see {help dwlsmv##covariates:Covariates}{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}every parameter, free and fixed, in the order thresholds,
loadings, regressions, factor (co)variances, residual covariances of
indicators; a fixed parameter carries its value{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix of the estimates, exactly zero
in fixed rows and columns; not posted for a fit that did not converge{p_end}
{synopt:{cmd:e(df_b)}}with {cmd:vce(cluster)}, the degrees of freedom of each parameter in {cmd:e(b)}; missing
for a fixed one{p_end}
{synopt:{cmd:e(N_clust_g)}}with {cmd:vce(cluster)} and {opt group()}, the number of clusters in each group{p_end}
{synopt:{cmd:e(Cns)}}one row per fixed parameter, selecting that column at its
value (posted only when some parameter is fixed){p_end}
{synopt:{cmd:e(Cns_b)}}the same rows, posted instead of {cmd:e(Cns)} for a fit
that did not converge (Stata keeps {cmd:e(Cns)} for results with {cmd:e(V)}){p_end}
{synopt:{cmd:e(Resid)}}p x p residuals, sample minus model-implied
correlation, diagonal 0; rows and columns named by the indicators{p_end}
{synopt:{cmd:e(Nresid)}}p x p normalized residuals, diagonal missing, and
missing at a repaired or at-bound pair; not a test (see
{help dwlsmv##residuals:Residuals}){p_end}
{synopt:{cmd:e(MI)}}modification indices, one row per candidate, columns {cmd:class row col mi p epc sepc};
posted only with {opt mindices}; see {it:Modification indices in e(MI)} below{p_end}
{synopt:{cmd:e(bound)}}1 x P, one column per polychoric pair; 1 for a pair
included at the bound under {opt keepbound}, else 0{p_end}
{synopt:{cmd:e(codes)}}each indicator's values in the estimation sample, ascending, one row per
indicator (per group); {help dwlsmv_estat:estat reliability} reads them{p_end}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:Names in e(b).} A loading is {it:y}{cmd::}{it:F} ({cmd:_b[y2:F1]}); a
regression is {it:To}{cmd::}{it:From} ({cmd:_b[F2:F1]}); a variance is
{cmd:/var(}{it:F}{cmd:)} for an exogenous factor and
{cmd:/var(e.}{it:F}{cmd:)} for an endogenous one, fixed or free; a covariance
is {cmd:/cov(}{it:Fa}{cmd:,}{it:Fb}{cmd:)} with {cmd:e.} on each endogenous
factor; thresholds are {cmd:/}{it:y}{cmd::cut1}, ..., {cmd:/}{it:y}{cmd::cut}{it:(K-1)}
({cmd:_b[/y1:cut1]}). Structural names are those {cmd:sem} gives the same
model. Residual variances of the indicators are derived and not stored, and
neither is the standardized solution.
A residual covariance between two indicators is
{cmd:/cov(e.}{it:ya}{cmd:,e.}{it:yb}{cmd:)}, with {it:ya} the indicator that
comes first in {cmd:e(indicators)} ({cmd:_b[/cov(e.y1,e.y4)]}).

{p 4 4 2}
{bf:e(bound)'s stripe} is {it:varA}{cmd::}{it:varB}, so
{cmd:colnumb(e(bound), "q7_anx:q9_dep")} finds a pair. (A stripe element is
one name of at most 32 characters, so the {cmd:~~} form shown in the output
cannot be used there.)

{p 4 4 2}
{bf:Modification indices in e(MI).} {cmd:class} is 1 for a loading, 3 for a path, 2
for a factor covariance and 10 for a residual covariance, and the rows are in that
order. {cmd:row} and {cmd:col} are the positions of the two variables: the indicator
and the factor, the factor predicted and its predictor, or the two members of a
covariance. {cmd:mi} is RS. A row has the name the parameter would have in
{cmd:e(b)} if it were added, for example {cmd:y4:F1} or {cmd:/cov(e.y1,e.y4)}. A
missing value's code says why, the first that applies: {cmd:.r}, not identified if
added (all four statistics); {cmd:.d}, no usable denominator ({cmd:mi} and {cmd:p});
{cmd:.b}, the residual covariance of a repaired pair or a pair at the bound ({cmd:mi}
and {cmd:p}); {cmd:.s}, no standardized value ({cmd:sepc}). {cmd:e(MI)} is not posted for
a fit that did not converge, for a model with no candidate, or when there are more
candidates than {cmd:c(max_matdim)}; a note says which.

{p 4 4 2}
{bf:With {cmd:efa()}.} {cmd:e(b)} holds the rotated loadings, the factor
correlations and the thresholds. {cmd:e(V)} is the covariance of these rotated
estimates, over every column of {cmd:e(b)}; it is posted except when
{cmd:nose} in {cmd:e(rot)} is not 0 for some block, and then {cmd:e(properties)}
is {cmd:b eigen} rather
than {cmd:b V eigen}. {cmd:e(rank)} is the number of free parameters of the
unrotated model that was fitted, which is also the rank of {cmd:e(V)}. In an ESEM
fit, {cmd:e(b)} also holds the outside parameters under their usual names; the
rotated paths and covariances of the blocks are posted under those names too
(for example {cmd:G:F1}, {cmd:F3:F1}, {cmd:/cov(F1,G)} and
{cmd:/cov(e.F3,e.F4)}), and the block factors' variances (for a predicted block,
disturbance variances), fixed at 1, are not posted. {cmd:e(metric)} is
{cmd:unitvariance} when every factor is in a block; otherwise it is the
{opt metric()} of the outside factors.

{p 4 4 2}
The rotation results are kept per block. {cmd:e(rot)} and {cmd:e(crit)} have one
row per block, named {cmd:b1}, {cmd:b2}, ... in the order of the {opt efa()}
options, with a blank row equation, which is reserved for the group. The other
per-block names end in {cmd:_b}{it:k}. Read an entry by its row and column names,
not by position, as in {cmd:el(e(rot), rownumb(e(rot), "b1"), colnumb(e(rot), "minima"))}.
Check the spelling: Stata returns missing, with no error, for a name that is not
there.

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(n_efa)}}number of {opt efa()} blocks; posted by every {opt efa()}
fit and by no other{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(rot)}}rotation results, one row per block, with the columns:{p_end}
{synopt:{space 2}{cmd:starts}}rotation starts tried{p_end}
{synopt:{space 2}{cmd:converged}}starts that converged{p_end}
{synopt:{space 2}{cmd:minima}}distinct minima among the converged starts{p_end}
{synopt:{space 2}{cmd:atbest}}converged starts that reached the reported solution{p_end}
{synopt:{space 2}{cmd:Q}}geomin criterion at the reported solution{p_end}
{synopt:{space 2}{cmd:gpnorm}}its gradient norm (converged below 1e-5){p_end}
{synopt:{space 2}{cmd:gap}}criterion gap to the next distinct minimum; missing if
there is only one{p_end}
{synopt:{space 2}{cmd:cond}}condition number of the matrix used to compute the rotated
covariance; missing where it was not computed. There is one matrix for all blocks,
so every row holds the same number. Stored for inspection, with no cutoff; it does
not indicate how well the intervals cover{p_end}
{synopt:{space 2}{cmd:nose}}why {cmd:e(V)} is not stored: 1 the unrotated fit did
not converge, 2 it is inadmissible, 3 the weighted Jacobian is rank deficient, 4 the
criterion has a degenerate critical point (or a matrix it needs has a missing
value), 5 the covariance of the unrotated estimates is not available, 6 the identifying zeros
fell on a degenerate point (see {help dwlsmv##esemident:Identification}). 1, 3 and
5 concern the whole fit and appear in every row; 2, 4 and 6 appear in the row of
the block concerned (a missing value under 4 in every row). 0 means that no problem
was recorded for this block. It does not mean that {cmd:e(V)} exists, or that the
block was examined: another block may have stopped the standard errors first. To know
whether there are standard errors, check for {cmd:e(V)}, not one block's
{cmd:nose}{p_end}
{synopt:{cmd:e(crit)}}arguments of the rotation criterion, one row per block; column
{cmd:epsilon}, the geomin epsilon used{p_end}
{synopt:{cmd:e(Lambda_b}{it:k}{cmd:)}}rotated loadings of block {it:k}, its
indicators by its factors{p_end}
{synopt:{cmd:e(Phi_b}{it:k}{cmd:)}}covariance matrix of the factors of block
{it:k}: their correlations for an exogenous block, their total variances and covariances
for a predicted one{p_end}
{synopt:{cmd:e(Psi_b}{it:k}{cmd:)}}disturbance correlations of block {it:k};
posted for a predicted block only{p_end}
{synopt:{cmd:e(Ev)}}eigenvalues of the indicators' polychoric correlation matrix,
largest first, 1 x p; used by {helpb screeplot}{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(efa_b}{it:k}{cmd:)}}the factors of block {it:k}{p_end}
{synopt:{cmd:e(efa_items_b}{it:k}{cmd:)}}its indicators, in the order of the
indicator list, shared indicators included{p_end}
{synopt:{cmd:e(efa_role_b}{it:k}{cmd:)}}{cmd:exogenous} or {cmd:predicted}{p_end}
{synopt:{cmd:e(criterion_b}{it:k}{cmd:)}}the rotation criterion, {cmd:geomin}{p_end}
{synopt:{cmd:e(rotation_b}{it:k}{cmd:)}}the kind of rotation, {cmd:oblique}{p_end}
{synopt:{cmd:e(crit_input_b}{it:k}{cmd:)}}{cmd:raw}: what the criterion reads (see
{help dwlsmv##esemrot:What the rotation reads}){p_end}
{synopt:{cmd:e(rot_common_b}{it:k}{cmd:)}}{cmd:common}: one rotation for all
groups{p_end}
{p2colreset}{...}

{pstd}
Version 0.10.0 renamed some of these results; see
{help dwlsmv##migration:Changes in 0.10.0}.

{p 4 4 2}
{bf:e(V) after efa().} The rotated covariance is singular by construction: it has
m(m-1) more rows than its rank, {cmd:e(rank)}, summed over the blocks, and it is
not regularized.
{cmd:test} and {cmd:lincom} work as usual for ordinary combinations of the rotated
loadings and factor correlations. A combination that moves the rotated solution
along its own family of equivalent rotations (it mixes loadings and factor
correlations in a particular way) has variance zero; tests and intervals for such a
combination have no meaning, and Stata's handling of them depends on the sign of a
rounding residue, so it differs between computers: the constraint is dropped on
some and reported as decisive on others. Do not interpret them. The standard errors
in {cmd:e(V)} carry the caveat in
{help dwlsmv##efase:Remarks on rotated standard errors}.

{p 4 4 2}
{bf:With {cmd:invariance()}.} {cmd:e(b)} holds every group's parameters at
every level, in the order and with the names described in
{help dwlsmv##output:Output}, and adds each indicator's latent-response
intercept ({it:y}{cmd::}{it:tag}) and scale ({cmd:/scale(}{it:y}{cmd:)#}{it:tag})
and each factor's mean ({cmd:/mean(}{it:F}{cmd:)#}{it:tag}). Parameters the
level does not estimate, the first group's included, are posted at their
fixed values; {cmd:e(rank)} counts free parameters only. A parameter
constrained equal across groups appears once per group. {cmd:e(V)} divides by
N - G, G the number of groups, as lavaan does. {cmd:e(bread_ratio)} is
computed on all groups together, each weighted by its share of the
observations. {cmd:e(bound)}, {cmd:e(gamma_ratio)}, {cmd:e(gamma_ratio_raw)}
and {cmd:e(gamma_rank)} are not stored with groups in this version, and
{cmd:e(recovery)} is {cmd:none}. Also stored:

{synoptset 24 tabbed}{...}
{synopt:{cmd:e(invariance)}}the level: {cmd:configural}, {cmd:thresholds},
{cmd:metric} or {cmd:scalar}{p_end}
{synopt:{cmd:e(K)}}G x p matrix of category counts, rows named by group
value, columns by indicator{p_end}
{synopt:{cmd:e(canon)}}the model that was fitted, written out with the
level's equality constraints; {helpb difftest} refits from it{p_end}
{synopt:{cmd:e(canon_configural)}}the configural model the level was
generated from; equal to {cmd:e(canon)} for
{cmd:invariance(configural)}{p_end}
{synopt:{cmd:e(groupvar)}}the group variable{p_end}
{synopt:{cmd:e(keepbound)}}{cmd:keepbound} if specified{p_end}
{synopt:{cmd:e(datasignature)}}the signature of the indicators and the group
variable in the estimation sample, which {helpb difftest} checks{p_end}
{synopt:{cmd:e(datasignaturevars)}}the indicators and the group variable{p_end}
{p2colreset}{...}


{marker changes011}{...}
{title:Changes in 0.11.0}

{p 4 4 2}
{bf:Existing do-files.} No option or stored result was renamed or removed. One change can affect a model that
0.10.0 accepted: a factor (not one of an {opt efa()} block) that has one indicator, a free variance or loading, and
paths to two or more factors now starts those paths with the signs found in the data. Such models converge much
more often, and some that converged before can now reach a different solution. See
{help dwlsmv##oneitem:Factors with one indicator}.

{p 4 4 2}
{bf:New.}

{p2colset 8 11 13 2}{...}
{p2col:o}{cmd:vce(cluster} {it:id}{cmd:)}, standard errors and tests for persons sampled in clusters, also in
{helpb difftest}; see {help dwlsmv##cluster:Clustered data};{p_end}
{p2col:o}{help dwlsmv_estat:estat reliability}, the reliability of a sum score (categorical omega);{p_end}
{p2col:o}{helpb itemscreen}, overlap between pairs of items before a factor analysis;{p_end}
{p2col:o}{opt graph()} in {helpb efacompare}, the network of the items colored by factor;{p_end}
{p2col:o}{opt sort} with {opt efa()}, the loadings by size;{p_end}
{p2col:o}short forms of the options, such as {cmd:met(unit)} for {cmd:metric(unitvariance)}; the letters needed are
underlined under {help dwlsmv##syntax:Syntax}.{p_end}
{p2colreset}{...}


{marker migration}{...}
{title:Changes in 0.10.0}

{p 4 4 2}
Most of these changes concern {opt efa()} fits. Do-files that read the results of an
{opt efa()} fit from version 0.9.0 or earlier need the new names.

{p 4 4 2}
{bf:All fits: indicators that were left out.} Version 0.9.0 and earlier could leave indicators out
of a model without a message, when a list of indicators was a range with some of its members named
earlier in the model, as in {cmd:(F1 -> y1 y3 y5) (F2 -> y2-y4 y6)}, where {cmd:F2}
lost {cmd:y3}; a range with spaces around its dash, {cmd:y1 - y3}; or a wildcard, {cmd:y*}.
These lists are now read as {cmd:sem} reads them. Refit such a model: its degrees of freedom show
whether an indicator was missing.

{p 4 4 2}
{bf:All fits: last digits.} The final steps that refine a converged solution now keep their
progress when they cannot finish, so the last digits of some estimates and standard errors can
differ from version 0.9.0. Other results of fits without {opt efa()} are unchanged.

{p 4 4 2}
{bf:Retired results.} The names on the left are no longer posted. Stata gives no
error when a do-file reads a result that does not exist: a scalar is missing and a
macro is empty. {it:bk} is the block, {cmd:b1} for a model with one block, and
{cmd:e(rot)[}{it:bk}{cmd:, "starts"]} stands for the entry in that row and column.

{p2colset 8 30 32 2}{...}
{p2col:{it:0.9.0}}{it:0.10.0}{p_end}
{p2col:{cmd:e(rot_starts)}}{cmd:e(rot)[}{it:bk}{cmd:, "starts"]}{p_end}
{p2col:{cmd:e(rot_converged)}}{cmd:e(rot)[}{it:bk}{cmd:, "converged"]}{p_end}
{p2col:{cmd:e(rot_minima)}}{cmd:e(rot)[}{it:bk}{cmd:, "minima"]}{p_end}
{p2col:{cmd:e(rot_atbest)}}{cmd:e(rot)[}{it:bk}{cmd:, "atbest"]}{p_end}
{p2col:{cmd:e(rot_Q)}}{cmd:e(rot)[}{it:bk}{cmd:, "Q"]}{p_end}
{p2col:{cmd:e(rot_gpnorm)}}{cmd:e(rot)[}{it:bk}{cmd:, "gpnorm"]}{p_end}
{p2col:{cmd:e(rot_gap)}}{cmd:e(rot)[}{it:bk}{cmd:, "gap"]}{p_end}
{p2col:{cmd:e(rot_cond)}}{cmd:e(rot)[}{it:bk}{cmd:, "cond"]}, missing where
{cmd:e(rot_cond)} was not posted{p_end}
{p2col:{cmd:e(rot_eps)}}{cmd:e(crit)[}{it:bk}{cmd:, "epsilon"]}{p_end}
{p2col:{cmd:e(rot_nose)}}{cmd:e(rot)[}{it:bk}{cmd:, "nose"]}, a code in place of a
word: 0 for empty, 1 {cmd:unconverged}, 2 {cmd:inadmissible}, 3 {cmd:rank},
4 {cmd:critical}, 5 {cmd:acov}, 6 {cmd:chart}. A degenerate rotation, which version 0.9.0
could report as {cmd:rank}, is now 4{p_end}
{p2col:{cmd:e(efa)}}{cmd:e(efa_}{it:bk}{cmd:)}; to tell an {opt efa()} fit from
another, check whether {cmd:e(n_efa)} is missing{p_end}
{p2col:{cmd:e(rotation)}}{cmd:e(criterion_}{it:bk}{cmd:)} ({cmd:geomin}) and
{cmd:e(rotation_}{it:bk}{cmd:)} ({cmd:oblique}){p_end}
{p2col:{cmd:e(Lambda)}}{cmd:e(Lambda_}{it:bk}{cmd:)}{p_end}
{p2col:{cmd:e(Phi)}}{cmd:e(Phi_}{it:bk}{cmd:)}{p_end}
{p2col:{cmd:e(rot_input_}{it:bk}{cmd:)}}{cmd:e(crit_input_}{it:bk}{cmd:)}{p_end}
{p2colreset}{...}

{p 4 4 2}
{bf:Changed results.} {cmd:e(rot)} no longer has the column {cmd:eps}, so its later
columns have moved: read it by column name.
{cmd:e(rotation_}{it:bk}{cmd:)} was {cmd:geomin oblique} and is now
{cmd:oblique}. {cmd:e(metric)} is now {cmd:unitvariance} whenever every factor is in
a block, also with residual covariances. An indicator is now called inadmissible
when its communality over the whole model exceeds 1, not only over its block; this
can change the result for an indicator shared with an outside factor.

{p 4 4 2}
{bf:New results.} {cmd:e(crit)}, {cmd:e(criterion_}{it:bk}{cmd:)},
{cmd:e(crit_input_}{it:bk}{cmd:)} and, for a predicted block,
{cmd:e(Psi_}{it:bk}{cmd:)}; {cmd:e(efa_role_}{it:bk}{cmd:)} can now be
{cmd:predicted}. See {help dwlsmv##results:Stored results}.

{p 4 4 2}
{bf:Saved results.} {opt efa()} results saved with {cmd:estimates save} by version
0.3.0 to 0.9.0 cannot be redisplayed: {cmd:dwlsmv} without a model stops with rc 198,
names the version that made them and asks you to refit the model. Saved results of
other fits still redisplay.

{p 4 4 2}
{bf:Messages.} The refusals for an indicator, a path or a covariance that involves
only some of a block's factors now give the reason, so their text has changed; the
return code is still 198. The refusals of a second block and of a path into a block are
gone: both are now fitted.


{marker references}{...}
{title:References}

{p 4 8 2}
Asparouhov, T., and B. Muthén. 2006. Robust chi square difference testing with
mean and variance adjusted test statistics. Mplus Web Notes: No. 10.
{p_end}

{p 4 8 2}
Asparouhov, T., and B. Muthén. 2009. Exploratory structural equation modeling.
{it:Structural Equation Modeling: A Multidisciplinary Journal} 16: 397{c -}438.
{browse "https://doi.org/10.1080/10705510903008204"}. Also at
{browse "https://www.statmodel.com/download/SEM-Asparouhov2009.pdf"}.
{p_end}

{p 4 8 2}
Asparouhov, T., and B. Muthén. 2010. Simple second order chi-square correction.
Mplus technical note, May 3, 2010.
{browse "https://www.statmodel.com/download/WLSMV_new_chi21.pdf"}.
{p_end}

{p 4 8 2}
Muthén, B. 1984. A general structural equation model with dichotomous, ordered
categorical, and continuous latent variable indicators. {it:Psychometrika} 49: 115{c -}132.
{p_end}

{p 4 8 2}
Muthén, B., S. H. C. du Toit, and D. Spisic. 1997. Robust inference using
weighted least squares and quadratic estimating equations in latent variable
modeling with categorical and continuous outcomes. Unpublished manuscript.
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
The layout of the output tables was inspired by {cmd:polysem}, by Yusuf Toyin Yusuf
({browse "https://ideas.repec.org/c/boc/bocode/s459955.html"}).
{p_end}

{p 4 4 2}
Development of {cmd:dwlsmv} was assisted by Claude Code (Anthropic), predominantly
using Claude Opus models. The author reviewed and tested all code and is responsible
for any errors.
{p_end}


{marker alsosee}{...}
{title:Also see}

{p 4 13 2}
Help:  {manhelp sem SEM}, {manhelp gsem SEM}, {manhelp nlcom R}, {helpb difftest}, {helpb efacompare},
{helpb itemscreen}, {help dwlsmv_estat:estat reliability}
{p_end}
