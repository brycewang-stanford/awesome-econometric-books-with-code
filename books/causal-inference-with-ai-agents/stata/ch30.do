* Chapter 30. Off-Policy Evaluation
* https://brycewang-stanford.github.io/statspai-book/chapters/30-off-policy.html
* Run from the book's folder.
cd data/ch30

* --- The four estimators ---
use logs30, clear
generate byte rule_a = cond(new, cond(score < 0.7, 1, 0), ///
    cond(score < 0.45, 1, cond(score < 0.85, 2, 0)))
generate double w = (action == rule_a) / prob
generate double w_reward = w * reward
mean w_reward
mean reward [pweight = w]
