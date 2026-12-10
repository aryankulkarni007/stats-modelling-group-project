Week 2:
We decided that everyone would make their own version of each weeks work
because some weeks' tasks are interdependent,
so for the sake of continuity, it would be easier to have your own version

Week 11:
Preliminary questions for the group project

1. Which players are most at risk of injury, and how does training load matter equally for everyone
2. How much do venue and opponent strength shape Ashford's results?
3. What determines a player's playing time

Group report (reports/group/report.tex, code in report.R):

Injury model variant. Decision: use the "hinge" model,
injured ~ age_c + prev_injuries + I(pmax(age_c, 0) * load_c),
where training load only acts above age 25.
Evidence (reports/group/output/q1-compare.txt): same number of parameters as
the product model age_c * load_c, lower AIC (532.4 vs 535.3), Hosmer-Lemeshow
p between 0.33 and 0.80 for 5 to 15 groups (product: p = 0.003 at 10 groups),
and 4.1 expected injuries among the 37 players aged 21 or under on load 4-5,
where 5 were observed (product: 2.6).
Rejected: the product interaction, because it implies heavy training protects
young players (load odds ratio 0.71 at age 20), which the data do not show.
Caveat, stated in the report: the knot at 25 was chosen after looking at the
data.

Match results: proportional-odds model (polr) on venue + opponent rank.
Multinomial fits no better (p = 0.42). Interaction not needed (p = 0.60).

Playing time: Tobit (censored at 3960) on position + training load. Age,
previous injuries and BMI dropped (F test p = 0.91). The Tobit raises the
goalkeeper effect by about 60 minutes over the linear model.

Mixed models (week 11) are reported as checks only: club variance is zero for
injury and 2% for minutes.
