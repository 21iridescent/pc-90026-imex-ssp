# PC-90026 research log · 13 December 2026

The starting point was the 0.200086 published numerical tableau. Antigravity used a constrained search and decimal Newton polishing on a fixed 22-coordinate support. Allowing all 22 equality rows in the search produced a nearly singular system. Removing one condition and fixing one active coordinate allowed a square solve. An interval contraction and a nonzero minor then closed the exact order conditions.

The Codex audit reproduced the score with the upstream checker and cross-checked all 441 Jacobian entries at the box center using rational implicit differentiation. Earlier diagnostic bounds had been rounded down. The corrected upper estimates are 4.936e-71 and 9.338e-34. A nearby feasible point improves the unrounded radius slightly, so stationarity is not claimed. Search failures do not rule out other tableaux.

After comparison with Zhang's #732 we used the visit bound to localize the three intermediate nodes and used bᵀA to exclude the remaining maximum. The verifier checks the decisive rational signs. The independent moment certificates are looser for the IMEX problem. See the README for the commands, verification.txt for outcomes and trace/ for the scope of the available technical history.
