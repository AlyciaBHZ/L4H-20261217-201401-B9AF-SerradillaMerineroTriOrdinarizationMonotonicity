# Lean4Human publication

**Status: preparing**

The portal freezes the statement below and registers the exact [Lean target](../../targets/proposition/Target.lean). The [Mathesis worksheet](../../PROPOSITION.md) describes source review and admission.

## Title

    Monotonicity of tri-ordinarization counts at fixed depth

## Original statement

    Prove that for every genus $g\ge 3$ and every positive integer depth $r$, the tri-ordinarization counts satisfy
    $$
    t_{g,r}\le t_{g+1,r}.
    $$

## Source or original work

    José Miguel Serradilla-Merinero, Beyond quasi-ordinarization: swapping the multiplicity for a large gap, arXiv:2612.26281v1, 16 December 2026. Section 8, Question 8.1, first clause, p. 18. The count is defined in Section 6, pp. 13–14. Remark 6.5, p. 16, reports the finite computations.

## Definitions and assumptions

    A numerical semigroup is an additive submonoid $S$ of $\mathbb N_0$ with finite complement. Its genus is the number of gaps $g=\#(\mathbb N_0\setminus S)$ and its multiplicity $m$ is its least positive element. For $g\ge3$, write $F_1>F_2>F_3$ for its three largest gaps. The count $t_{g,r}$ includes exactly the semigroups of genus $g$ with $m\le g-2$ for which $(S\setminus\{m\})\cup\{F_3\}$ is a numerical semigroup and $\#\{s\in S:0<s\le g-2\}=r$. The swap already contains zero and has finite complement, so its validity is equivalent to additive closure.
