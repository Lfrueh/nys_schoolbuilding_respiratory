# Methods: assigning schools to cases

*Draft methods text, written from `R/03_prep_school_data/` (scripts 00-04, 06, 07),
the helper functions they use, and the saved tuning results in
`results/data_prep/school_crosswalks/`. Describes only method D (primary) and
method A (sensitivity analysis). Items in [brackets] need confirming.*

## Overview

Residential block group is the only geographic information we have for each
visit, so we could not observe which school a child attended. For every
non-New York City block group, grade (kindergarten through 12th) and school
year, we assigned the school or schools that children living there were
likely to attend, and gave each case the building quality of its assigned
school(s). A child's grade was taken from age at the visit (age 5 =
kindergarten, age 17 = 12th grade), and the school year from the visit date
(September through December belong to the school year ending the following
June; January through August belong to the school year ending that June). Two assignment
methods were used. Both begin from the same set of candidate schools.

## Candidate schools (both methods)

**Schools.** School characteristics came from the National Center for
Education Statistics Common Core of Data (CCD), pulled from the Urban
Institute Education Data Portal for school years 2004-05 through 2019-20 (a
school year is referred to by the year it ends). Schools were identified by
their NCES school identifier, with location (latitude and longitude), the
district, and enrollment in each grade. We excluded schools operated by
Boards of Cooperative Educational Services (BOCES), charter schools, and
special education schools, and schools in New York City. A school excluded in
any year was excluded in all years, because the portal's school type is
mis-coded in some years.

**Serving district.** Block group boundaries were the 2010 Census
cartographic boundaries. School district boundaries for each school year came
from the Census Bureau TIGER/Line school district files (2011-2020) and
older vintages for 2006, 2008, 2009 and 2010 [source of older vintages:
confirm]; where there was no file for a school year (2005 and 2007) the
nearest available year was used. For each block group and grade, we took the
districts whose boundaries overlapped the block group by at least 1% of its
area and whose grade range (lowest to highest grade) included the grade. The
district with the largest share of the block group's area was the serving
district. If that district ran no school for the grade (for example, districts
that pay for older students to attend elsewhere), the district with the next
largest overlap that did run one was used instead, which affected about 0.4%
of block group-grade-years.

**Candidate schools.** The candidates were the schools of the serving district
that reported more than 0 students in the grade that year (the grade range
listed in the directory is often too wide, so reported enrollment was used).
For each candidate we computed the straight-line distance between the
population-weighted centroid of the block group (2010 Census) and the school,
in an equal-area projection (EPSG:5070). About half of block group-grade-years
(51%) had a single candidate school, so every assignment method gives the same
answer there.

## Method A: enrollment-weighted district

Each candidate school received a weight proportional to its enrollment in the
child's grade that year, scaled to sum to 1 across the candidates:

w(j) = E(j) / sum of E(k) over the candidate schools k,

with E(j) the grade-level enrollment of school j. Because the weights do not
depend on distance, every block group in a district shares the same weights.
Building quality for a case was the weighted average of the values of the
candidate schools, with the weights rescaled over the schools that had a
value. This method uses the district as the unit of assignment, and is
used only in sensitivity analyses.

(In the code this is the family w(j) proportional to E(j)^alpha times
(1/distance)^beta with alpha = 1 and beta = 0.)

## Method D: one school, tuned to attendance zones

Method D assigns a single school to each block group, grade and school year:
the candidate school with the highest score,

score(j) = E(j)^alpha × (1 / max(d(j), 100 m))^beta,

where E(j) is grade-level enrollment, d(j) is the distance from the block
group centroid, and distances under 100 m are set to 100 m so that a school at
the centroid does not get an infinite score. Ties (rare) were broken at
random. Only the ratio of alpha to beta changes which school has the highest
score, so alpha was fixed at 1 and beta was tuned. beta = 0 selects the
largest school and large values select the nearest school.

**Tuning data.** We tuned beta to reproduce the attendance zones in the
National Center for Education Statistics School Attendance Boundary Survey
(SABS) for 2013-14. For each non-New York City block group and grade, the
reference school was the school whose attendance zone contained the block
group centroid. We dropped zones that carry no information about school choice
(districts with one school and districts with open enrollment), cells covered
by overlapping zones for the same grade, cells whose zone school was not one
of our candidates (for example a charter school or a school with no enrollment
in the grade), and cells with only one candidate. This left 18,313 block
group-grade cells for tuning (13,903 elementary, 2,845 middle and 1,565 high
school).

**Tuning procedure.** For each value of beta in a grid of 0, 0.25, 0.5, 0.75,
1, 1.5, 2, 3, 4, 6, 8 and 12, we computed accuracy, the share of cells in which
the assigned school was the SABS school. Districts were randomly divided into
a training set (70%) and a held-out test set (30%; random seed 20260413) so
that neighboring block groups of one district were never on both sides.
We chose one value of beta for all grades, on the training districts only.

**Result.** Accuracy was highest on the training districts at **beta = 2
(alpha = 1)**: 77.6% (12,767 cells), against 73.6% in the held-out districts
(5,546 cells). For comparison, held-out accuracy was 28.7% for the largest
school (beta = 0), 71.4% at beta = 1, and 72.9% for a value so large that the
nearest school is chosen (beta = 12). By grade level at beta = 2, held-out
accuracy was 74.2% for elementary (K-5), 65.4% for middle (6-8) and 78.6% for
high school (9-12). The same beta = 2 was applied to all grades and all school
years 2005 through 2020, although the tuning data are from 2013-14 only.

## Linking to cases

Each case was linked to the assigned school(s) of its residential block
group, age-based grade and school year, and received the building quality of
that school (method D) or the enrollment-weighted average over the candidate
schools (method A), as described in the building quality methods.
