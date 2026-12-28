# Mathematical derivations

**Whenever you introduce a matrix, explain what its rows and columns represent.** Give
the meaning of a typical entry alongside the dimensions. This applies to every matrix in a
worked example, including square matrices where both axes index the same quantities.

For example, suppose a 4 × 3 matrix has one row per genetic variant and columns for ME/CFS,
fibromyalgia and multisite pain, in that order. The entry in row 2, column 3 is the signed
effect of variant 2 on multisite pain.

When factoring that matrix, explain how the two smaller matrices fit together. The first
has variants as rows and factors as columns. The second has factors as rows and traits as
columns. Column 1 of the first gives the variant weights for the trait profile in row 1 of
the second.

## Show the algebra that carries the argument

**Write out the algebra that connects a definition or assumption to a conclusion.**
Use prose to explain why a step is useful and equations to show how it works. When
applying a named rule, show it with the quantities in the problem. If a substitution,
cancellation or change of notation makes the result recognizable, give it its own
line in a chain of equalities.

For example, let $D$ be the observed event, $S$ a binary indicator,
$\alpha=P(S=1)$ and $L_i=P(D\mid S=i)$. When describing the evidence as a
prior average, show the law of total probability before abbreviating the terms.

$$
\begin{aligned}
P(D) &= P(S=0)P(D\mid S=0) + P(S=1)P(D\mid S=1) \\
     &= (1-\alpha)L_0 + \alpha L_1.
\end{aligned}
$$

A useful check is whether a reader can follow the equalities from the original
quantities to the final expression without having to supply the key step.
