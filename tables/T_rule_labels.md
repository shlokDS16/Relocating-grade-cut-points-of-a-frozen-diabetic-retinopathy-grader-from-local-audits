# T_rule_labels: reader labels for the nine rules (DECISIONS D0024; one set for figures, captions, Methods table and text)

| Reader label (exact) | Code name | Definition (frozen plan, s.3.2) | Needs target labels | Status |
|---|---|---|---|---|
| Shipped cut-points | shipped | Source cut-points t1 to t4 of the frozen grader, left alone | no | reference |
| Refit lower two cuts, carry upper gaps (pre-specified remedy) | rule_n | t1 and t2 refit on the audit; t3 and t4 follow t2 with the source gaps | yes | confirmatory at 0\|1; pre-stated descriptive at 2\|3 and 3\|4 |
| Refit lowest cut only (pre-stated variant) | rule_t1 | t1 refit on the audit; t2 to t4 kept at shipped values, except that monotone clipping raises t2 to t1 when t1 passes it | yes | pre-stated comparator |
| Refit all four cuts (exploratory) | refit_free | Each of t1 to t4 refit on the audit, no gap constraint | yes | exploratory |
| Common shift of all cuts | offset1 | One shift applied to all four cuts, chosen on the audit | yes | comparator |
| Affine score map (exploratory) | affine | Scale and shift of the score, chosen on the audit; source cuts act on the mapped score | yes | exploratory |
| Label-free shift (EM) | em_offset | Cuts from an expectation maximization prior estimate on unlabelled target scores | no | comparator |
| Label-free quantile matching | qmatch | Cuts at score quantiles that match the grade prior estimated by expectation maximization | no | comparator |
| Constant majority grade | majority | Every image receives the most frequent audit grade | yes | control |

Source of definitions: research\PREREG.md lines 66-72. Code names are kept in scripts and the ledger only.
