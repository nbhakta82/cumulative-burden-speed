| input | what | base case | r_direct | r_python | r_rust | python_numpy | python_numba | rust |
|---|---|---|---|---|---|---|---|---|
| days_shift_rounds_away | ages in days: crprep's tie-breaking shift of 2e-13 is lost in floating point | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| years_exact_ties | exact ties on a years scale (the intended tie rule) | ok | matches | matches | matches | matches | matches | matches |
| chain_near | three times in a chain of near ties | 20 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| days_event_at_entry_merge | ages in days, an event at entry that the base case merges with the entry | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| days_event_at_entry_conservative | ages in days, one very large age: the guard warns although nothing is merged | 40 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| replicate_hazard | 1,249 subjects: weights near 1e307 overflow the base case's sums in one resample | 18 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| reciprocal_overflow | 1,034 subjects: a weight of 1e-310 makes a reciprocal overflow | 15 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow | 1,030 subjects: the base case's risk sums overflow on the full data | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| risk_sum_overflow2 | 1,027 subjects: a similar entry pattern that does not overflow | 45 of 100 replicates fail | errors | errors | errors | errors | errors | errors |
| inactive_invalid_order | a record whose entry is after its exit, in a later order that has no events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| sparse_origin_bins | few subjects at risk at the late event times | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| close_entry | an entry 1e-8 before an exit (near tie) | 21 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| entry_censor | a censoring exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_event | an event exactly at entry | ok | matches | matches | matches | matches | matches | matches |
| entry_exit_cross | a subject whose entry is at the same time as the exit of other subjects | 16 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| gaps_and_death | disjoint risk intervals | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| grid_collisions | event times that collapse onto one grid point | ok | matches | matches | matches | matches | matches | matches |
| infinite_time | an infinite time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| missing_time | a missing time | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| nodelay_negatives | negative times without delayed entry | ok | errors | errors | errors | errors | errors | errors |
| numeric_like_interleaved | ids that look like numbers, rows interleaved | ok | matches | matches | matches | matches | matches | matches |
| post_death_event | an event recorded after the subject's death | ok | matches | matches | matches | matches | matches | matches |
| pre_entry | records before entry | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| quoted_id | a quoted id containing a comma | ok | matches | matches | matches | matches | matches | matches |
| single_subject | one subject | ok | matches | matches | matches | matches | matches | matches |
| split_exit | an exit 1e-8 after another exit (near tie) | 5 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| tiny_interval | an interval of length 1e-8 (near tie) | stops: Execution halted | no reference | no reference | no reference | no reference | no reference | no reference |
| two_first_ids | two distinct numeric-looking text ids | ok | matches | matches | matches | matches | matches | matches |
| two_tied_events | two events of one subject at the same time | ok | matches | matches | matches | matches | matches | matches |
| whitespace_id | ids that differ only by spaces | ok | matches | matches | matches | matches | matches | matches |
| zero_entry_selected_order | delayed entry in the data but not in the order with the events | stops: Execution halted | errors | errors | errors | errors | errors | errors |
| bootstrap_only_tie | a pair of times that is a near tie only in some bootstrap resamples | ok | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| shifted_reverse_pair | a pair of times that is a near tie only after survival's own time shifts | 2 of 100 replicates fail | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) | differs (flagged) |
| order_loses_delayed | an event order whose only subject with a non-zero entry is missing from some resamples | 23 of 100 replicates fail | matches | matches | matches | matches | matches | matches |
| undefined_tail | a later event whose weights are undefined | stops: Execution halted | errors | errors | errors | errors | errors | errors |
