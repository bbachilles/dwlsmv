{smcl}
{viewerjumpto "Syntax" "dwlsmv_estat##syntax"}{...}
{viewerjumpto "Description" "dwlsmv_estat##description"}{...}
{viewerjumpto "Options" "dwlsmv_estat##options"}{...}
{viewerjumpto "What the number means" "dwlsmv_estat##meaning"}{...}
{viewerjumpto "Which items are added up" "dwlsmv_estat##sets"}{...}
{viewerjumpto "Reversed items" "dwlsmv_estat##reversed"}{...}
{viewerjumpto "The interval" "dwlsmv_estat##interval"}{...}
{viewerjumpto "Several groups" "dwlsmv_estat##groups"}{...}
{viewerjumpto "When no value is shown" "dwlsmv_estat##missing"}{...}
{viewerjumpto "Comparison with semTools" "dwlsmv_estat##semtools"}{...}
{viewerjumpto "Examples" "dwlsmv_estat##examples"}{...}
{viewerjumpto "Stored results" "dwlsmv_estat##results"}{...}
{viewerjumpto "References" "dwlsmv_estat##references"}{...}
{viewerjumpto "Author" "dwlsmv_estat##author"}{...}
{viewerjumpto "Also see" "dwlsmv_estat##alsosee"}{...}
{title:Title}

{p2colset 5 28 30 2}{...}
{p2col:{cmd:estat reliability} {hline 2}}Reliability of a sum score (omega) after {cmd:dwlsmv}{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 16 2}
{cmd:estat} {cmdab:rel:iability} [{cmd:,} {opt item:s(varlist)} {opt tot:al} {opt rev:erse(varlist)} {opt l:evel(#)}]


{marker description}{...}
{title:Description}

{p 4 4 2}
{cmd:estat reliability} reports how reliable the score is that you get by adding
up ordinal items. The coefficient is that of Green and Yang (2009), often called
categorical omega. It is computed from the {helpb dwlsmv} results in memory;
nothing is fitted again, and the data are not needed.

{p 4 4 2}
By default there is one value for each factor, for the sum of its items.


{marker options}{...}
{title:Options}

{p 4 8 2}
{opt items(varlist)} reports the sum of the named items instead of one value
per factor. Name at least two indicators of the model.

{p 4 8 2}
{opt total} adds the sum of all the model's indicators.

{p 4 8 2}
{opt reverse(varlist)} reverses the named items before they are added up.

{p 4 8 2}
{opt level(#)} sets the confidence level; see {helpb level}.


{marker meaning}{...}
{title:What the number means}

{p 4 4 2}
Omega is the share of the sum's variance that comes from the factors in the
model. Equivalently, it is the correlation between two such sums from
parallel sets of items, answered by the same people.

{p 4 4 2}
{bf:It is about a score you add up.} A construct that stays latent in your model
is already separated from measurement error, so it needs no reliability
correction. Judge it by its loadings and by how well the model fits.

{p 4 4 2}
{bf:All factors count as true score.} The value says how repeatable the sum is,
not how well it measures one factor. A sum over several factors, or over items
that load on more than one, can be very repeatable and still mix different
things.

{p 4 4 2}
{bf:Residual covariances count as error.} If you think of the content that two
items share as part of what you want to measure, model it as a factor.

{p 4 4 2}
{bf:The model has to fit first.} The value is only as good as the model. If two
items are related beyond their factors and the model leaves that out, omega is
too high, and its interval does not warn you.

{p 4 4 2}
{bf:Item codes count.} The sum uses the values in your data. An item coded 1, 2, 5
adds 1, 2 or 5.

{p 4 4 2}
{bf:Ordinal omega and ordinal alpha are not shown.} They describe the sum of the
continuous responses assumed to lie behind the items, which nobody observes or
adds up. They are usually higher than the reliability of the real sum. For a
guide to choosing among the coefficients, also with correlated residuals, see
Viladrich, Angulo-Brunet, and Doval (2017).

{p 4 4 2}
There is no cutoff in the output. How reliable a score must be depends on what
it is used for.


{marker sets}{...}
{title:Which items are added up}

{p 4 4 2}
Without options:

{p2colset 8 11 13 2}{...}
{p2col:o}each factor with at least two items gets a value, if none of those items
also loads on another factor;{p_end}
{p2col:o}an {opt efa()} block gets one value, for all its items. The value does not
depend on the rotation. A rotated factor gets none of its own, because every
item of the block loads on every factor;{p_end}
{p2col:o}if an item loads on two factors, those factors get no value, and a note says
so. Name the items of your score in {opt items()};{p_end}
{p2col:o}a second-order factor has no items of its own and gets no value. Use
{opt total}, or {opt items()} for the items under it.{p_end}
{p2colreset}{...}

{p 4 4 2}
A loading fixed at 0 does not count as a loading.


{marker reversed}{...}
{title:Reversed items}

{p 4 4 2}
An item worded the other way lowers the reliability of the sum unless it is
recoded first. {cmd:estat reliability} never reverses an item by itself, because it
cannot know what you added up. If an item runs against the others, a note names
it. If your score uses the recoded item, add it to {opt reverse()}, or recode it
and fit the model again; the two give the same value.

{p 4 4 2}
If as many items point one way as the other, the note names both sides, because
the results cannot tell which side is the reversed one.


{marker interval}{...}
{title:The interval}

{p 4 4 2}
The interval is computed for log(1 - omega) and transformed back, so it is not
symmetric around omega and never reaches 1. A lower limit below 0 is shown
as 0. The standard error is that of omega itself. After a fit with {cmd:vce(cluster} {it:id}{cmd:)} both take the clustering into
account, and the interval uses the t distribution with {cmd:e(df_r)} degrees of freedom.

{p 4 4 2}
In simulations of correctly specified one-factor models with 200 or more
observations, 95% intervals contained the true value in 93% to 96% of samples.
The simulations used an R version of the estimator. Expect less with 100
observations (down to about 90%), and with a few binary items that load weakly,
where many samples gave no usable result at all.


{marker groups}{...}
{title:Several groups}

{p 4 4 2}
After a fit with {cmd:group()}, each group gets its own value. Two groups can have
different values even when all loadings and thresholds are equal, for example
because the factor varies less in one of them. So a difference is not evidence
against measurement invariance, and equal values are not evidence for it. No test
of a difference is offered.

{p 4 4 2}
If an item takes different values in the groups, their scores are not on one
scale, and a note says so.


{marker missing}{...}
{title:When no value is shown}

{p 4 4 2}
{cmd:estat reliability} is refused after a fit that did not converge and after a fit
with a covariate.

{p 4 4 2}
A value is missing, with the reason in a note, when the estimates for its items
are impossible, for example a negative residual variance. Values for
other items are still shown. If the fit has no standard errors, or an item's
residual variance is practically 0, the value is shown without a standard error.


{marker semtools}{...}
{title:Comparison with semTools}

{p 4 4 2}
{cmd:compRelSEM()} in the R package semTools computes the same coefficient. By default
it takes the items' total covariances from the sample; {cmd:estat reliability} takes
them from the model. Set {cmd:obs.var = FALSE} there to compare the two. With several
groups whose factor means differ, the two may not agree: here the means count,
because they shift the thresholds a group faces.


{marker examples}{...}
{title:Examples}

{p 4 4 2}
One value per factor, then the total as well:

{p 8 12 2}{cmd:. dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6)}{p_end}
{p 8 12 2}{cmd:. estat reliability}{p_end}
{p 8 12 2}{cmd:. estat reliability, total}{p_end}

{p 4 4 2}
A score that uses four of the items, one of them reversed:

{p 8 12 2}{cmd:. estat reliability, items(y1 y2 y4 y5) reverse(y2)}{p_end}


{marker results}{...}
{title:Stored results}

{p 4 4 2}
{cmd:estat reliability} stores the following in {cmd:r()}:

{synoptset 16 tabbed}{...}
{p2col 5 16 20 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations of the fit{p_end}
{synopt:{cmd:r(level)}}confidence level{p_end}

{p2col 5 16 20 2: Macros}{p_end}
{synopt:{cmd:r(reversed)}}items reversed with {opt reverse()}{p_end}
{synopt:{cmd:r(against)}}items that run against the others; with an even split, one of the two sides{p_end}

{p2col 5 16 20 2: Matrices}{p_end}
{synopt:{cmd:r(table)}}one row per score (and group), with columns {cmd:items}, {cmd:omega},
{cmd:se}, {cmd:ll}, {cmd:ul}, and {cmd:status}{p_end}
{synopt:{cmd:r(sets)}}scores by indicators: 1 in the score, -1 in it reversed, 0 not in it{p_end}

{p 4 4 2}
{cmd:status} is 0 for a full result; 1 thresholds out of order or a scale factor
not above 0; 2 a negative residual variance; 3 impossible covariances from the
factors; 4 impossible residual covariances; 5 impossible model-implied
correlations; 6 a value without a standard error.

{p 4 4 2}
The other {helpb estat} subcommands work after {cmd:dwlsmv} as they do after other
commands.


{marker references}{...}
{title:References}

{p 4 8 2}
Green, S. B., and Y. Yang. 2009. Reliability of summed item scores using
structural equation modeling: An alternative to coefficient alpha.
{it:Psychometrika} 74: 155{c -}167.
{browse "https://doi.org/10.1007/s11336-008-9099-3"}.
{p_end}

{p 4 8 2}
Viladrich, C., A. Angulo-Brunet, and E. Doval. 2017. A journey around alpha and
omega to estimate internal consistency reliability. {it:Anales de Psicología}
33: 755{c -}782.
{browse "https://doi.org/10.6018/analesps.33.3.268401"}.
{p_end}


{marker author}{...}
{title:Author}

{p 4 4 2}
Erik Ruzek{break}
ORCID: {browse "https://orcid.org/0000-0002-0931-1951"}{break}
Source and issues: {browse "https://github.com/bbachilles/dwlsmv"}
{p_end}


{marker alsosee}{...}
{title:Also see}

{p 4 13 2}
Help:  {helpb dwlsmv}, {helpb difftest}, {helpb efacompare}, {manhelp estat R}
{p_end}
