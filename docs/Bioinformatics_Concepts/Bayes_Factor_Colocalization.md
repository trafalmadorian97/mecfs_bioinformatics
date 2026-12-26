# Bayes Factor Colocalization

Bayes factor colocalization[@giambartolomei2014bayesian] is a [colocalization](Colocalization.md) method which is simple, but which requires strong assumptions.  It forms the basis for more advanced colocalization methods.



## Data generating model

We are interested in determining whether two traits share a causal variant at a locus. Assume initially that both traits are quantitative.  Assume the following generative model:


- There are two GWAS, one for each of the two traits.  There are $N_1$ participants in the first GWAS and $N_2$ participants in the second GWAS.
- There are $Q$ genetic variants at the locus of interest.
- $y_k\in\mathbb{R}^{N_k}$ is the vector of phenotypes for participants in GWAS $k$.
- $G_k \in \mathbb{R}^{N_k \times Q}$ is the genotype matrix for GWAS $k$ at the locus.
- $g_{k,i}\in\mathbb{R}^{N_k}$ is the $i$th column of $G_k$.
- $\beta_{k}\in\mathbb{R}^{Q}$ is the vector of true joint variant effect sizes for trait $k$.
- $\hat\beta_{k,i}\in\mathbb{R}$ is the GWAS marginal regression coefficient of variant $i$ in GWAS $k$.
- $V_{k,i}\in\mathbb{R}$ is the true squared standard error of $\hat\beta_{k,i}$.
- $\hat V_{k,i}$ is the sampling estimate of $V_{k,i}.$
- $\epsilon_k\in\mathbb{R}^{N_k}$ is the part of $y_k$ not determined by variants at the locus.  $\epsilon_k$ includes the effects of the environment and other loci.
- $\sigma^2_k>0$ is the variance of the components of $\epsilon_k$.


[//]: # (TODO: Add section at the end going from Bayes factor to approximate Bayes factor by substituting \hat V for V.)

Our data generating model is:

$$
\begin{align}
y_k &= G_k \beta_k + \epsilon_k  \label{dg_model} \\
\epsilon_k &\sim N(0,\sigma^2_k I).
\end{align}
$$






We require $\epsilon_1$ and $\epsilon_2$ to be independent.  This requirement can be satisfied by assuming that there are no participants in common between the two studies.



## Category vectors

Variant $i$ is called causal for trait $k$ if $\beta_{k,i}\ne 0$.  Use $\mathcal{C}=\{0,1,2,12\}$  to express the 4 disjoint possibilities for any given variant:

- $0$: The variant is not causal.
- $1$: The variant is causal for trait 1 only.
- $1$: The variant is causal for trait 2 only.
- $12$: The variant is causal for both trait 1 and trait 2.

Call $\mathcal{C}^Q$ the set of category vectors.  Each category vector assigns a causal status to each variant.  Assume the causal status of the $Q$ variants are independent and the probabilities of the four possibilities are $p_0,p_1,p_2,p_{12}$.

The prior probability of category vector $c\in\mathcal{C}^Q$ is then

$$
\begin{align}
\prod_{i=1}^Q p_{c_i}. \label{P_def}
\end{align}
$$


Conditional on variant $i$ being causal for trait $k$, we assume the following distribution on effect sizes:

$$
\begin{align}
\beta_{k,i} | (i \text{ is causal for }k) \sim \mathcal{N}(0,\omega_k) \label{effect_prior}
\end{align}
$$ 

for some $\omega_k>0$.


## The single causal variant assumption


Let $\mathcal{A}$ denote the event that at most one variant is causal for each of the two traits.  We next define the function $\overline{S}$, whose domain is the set of category vectors corresponding to $\mathcal{A}$.  Let $\overline{S}(c):=(S_1,S_2)$, where $S_1$ is the index of the causal variant for trait 1 or $0$ if trait $1$ has no causal variant, and $S_2$ is the index of the causal variant for trait $2$ or $0$ if trait $2$ has no causal variant. A pair $(S_1,S_2)$ is called a configuration. There are $(Q+1)^2$ configurations.
 
Bayes factor colocalization operates conditional on  $\mathcal{A}$, the assumption that at most one variant is causal.  This assumption is unrealistic for some loci, but permits significant simplification.


## Hypotheses


We define 5 hypothesis, which partition the configurations:

- $H_0$ corresponds to the configuration $\mathcal{S}_0=\{ (0,0) \}$.  There are no causal variants at the locus.
- $H_1$ corresponds to the configurations $\mathcal{S}_1=\{ (i,0) : i \ge  1 \}$.  There is a causal variant for trait 1 but not trait 2.
- $H_2$ corresponds to the configurations $\mathcal{S}_2=\{ (0,j) : j \ge  1 \}$.  There is a causal variant for trait 2 but not trait 1.
- $H_3$ corresponds to the configurations $\mathcal{S}_3=\{ (i,j) : i,j \ge  1 ,i\ne j\}$. Both traits have causal variants at the locus, but they are different.
- $H_4$ corresponds to the configurations $\mathcal{S}_4=\{ (i,i) : i \ge  1\}$. The same variant is causal for both traits.

The illustration below shows how the hypotheses partition the configurations.



{{
static_img_embed("docs/_figs/coloc_configuration_grid.svg", width="100%")
}}

## Configuration odds

Define the following probability ratios:

$$
\begin{align}
\rho_1&:=\frac{p_1}{p_0}\\
\rho_2&:= \frac{p_2}{p_0}\\
\rho_{12}&:=\frac{p_{12}}{p_0}.
\end{align}
$$

Let $h\in \{0,1,2,3,4\}$. Let $S\in\mathcal{S}_h$. By $(\ref{P_def})$, we have,


$$
\begin{align}
P(S)&=
\begin{cases}
p_0^Q & h=0\\
p_1 p_{0}^{Q-1} & h=1\\
p_2 p_{0}^{Q-1} & h=2\\
p_1 p_2 p_{0}^{Q-2} & h=3\\
p_{12} p_{0}^{Q-1} & h=4\\
\end{cases} \label{unconditional_prob}
\end{align}
$$



Let $S^0:=(0,0)$. We have


$$
\begin{align}
&\frac{P(S|\mathcal{A})}{P(S^0|\mathcal{A})}\\
&=\frac{P(S \cap \mathcal{A}) / P(\mathcal{A})}{P(S^0 \cap \mathcal{A})/ P(\mathcal{A})} &\text{def of conditional probability}\\
&=\frac{P(S)}{P(S^0)} &\text{$S,S^0$ imply $\mathcal{A}$}\\
&=\frac{P(S)}{p_0^Q} & \text{by (\ref{P_def}),}\\
&=\begin{cases}
1 & h=0\\
\rho_1 & h=1\\
\rho_2 & h=2\\
\rho_1 \rho_2 & h=3\\
\rho_{12} & h=4
\end{cases} & \text{by (\ref{unconditional_prob}).} 
\end{align}
$$


## Prior on the hypotheses

We compute the probability of each of the hypotheses.  We begin with unconditional probability, then move to probability conditional on $\mathcal{A}$.

There is one configuration corresponding to $H_0$, $Q$ configurations corresponding to $H_1$, $Q$ configurations corresponding to $H_2$, $Q(Q-1)$  configurations corresponding to $H_3$, and $Q$ configurations corresponding to $H_4$.  Thus, by $(\ref{unconditional_prob})$,

$$
\begin{align}
P(H_h)&=\begin{cases}
p_0^Q & h=0\\
Qp_1 p_{0}^{Q-1} & h=1\\
Qp_2 p_{0}^{Q-1} & h=2\\
Q(Q-1)p_1 p_2 p_{0}^{Q-2} & h=3\\
Qp_{12} p_{0}^{Q-1} & h=4\\
\end{cases} &\text{By (\ref{unconditional_prob}).} \label{hy_prob}
\end{align}
$$


$\mathcal{A}$ is the union of these disjoint hypotheses. Thus,

$$
\begin{align}
P(\mathcal{A}) &= P(H_0) + P(H_1) + P(H_2) +P(H_3) +P(H_4)\\
&= p_0^Q + Qp_1 p_{0}^{Q-1} + Qp_2 p_{0}^{Q-1} + Q(Q-1)p_1 p_2 p_{0}^{Q-2} + Qp_{12} p_{0}^{Q-1}.
\end{align}
$$


Now, compute the conditional probability of the hypotheses.


$$
\begin{align}
&P(H_h|\mathcal{A})\\
&=\frac{P(H_h \cap \mathcal{A})}{P(\mathcal{A})}\\
&=\frac{P(H_h)}{P(\mathcal{A})}\\
&=\begin{cases}
\frac{p_0^Q}{P(\mathcal{A})} & h=0\\
\frac{Qp_1 p_{0}^{Q-1}}{P(\mathcal{A})} & h=1\\
\frac{Qp_2 p_{0}^{Q-1}}{P(\mathcal{A})} & h=2\\
\frac{Q(Q-1)p_1 p_2 p_{0}^{Q-2}}{P(\mathcal{A})} & h=3\\
\frac{Qp_{12} p_{0}^{Q-1}}{P(\mathcal{A})} & h=4\\
\end{cases} &\text{By (\ref{hy_prob})}\\
&=\begin{cases}
\frac{1}{Z} & h=0\\
\frac{Q\rho_1}{Z} & h=1\\
\frac{Q\rho_2}{Z} & h=2\\
\frac{Q(Q-1)\rho_1\rho_2}{Z} & h=3\\
\frac{Q\rho_{1,2}}{Z} & h=4\\
\end{cases} \label{cond_h_prob} \\
\end{align}
$$

where we have defined $Z:=1+Q\rho_1 +Q\rho_2 +Q(Q-1)\rho_{1}\rho_2 + Q\rho_{1,2}$ and where in $(\ref{cond_h_prob})$ we divided the numerator and denominator by $p_0^Q$.




## Marginal GWAS regression coefficients

By the principles of ordinary linear regression, the marginal GWAS regression coefficient $\hat\beta_{i}$ is given by

$$
\begin{align}
\hat\beta_{i}&=\frac{g_{i}^T y}{\lVert g_{i}\rVert^2} \label{hat_beta_as_y}\\
&=\frac{g_{i}^T(G\beta + \epsilon)}{\lVert g_{i}\rVert^2} & \text{from (dg_model)}\\
&=\frac{g_{i}^TG\beta}{\lVert g_{i}\rVert^2}+ \frac{g_i^T\epsilon}{\lVert g_{i}\rVert^2}.
\end{align} 
$$

Thus we have the population standard error $V_i$ is given by


$$
\begin{align}
&V_{i}  \\ 
&=\mathrm{Var}(\hat\beta_{i})\\
&=\mathrm{Var}(\frac{g_i^T\epsilon}{\lVert g_{i}\rVert^2})\\
&= \frac{1}{\lVert g_{i}\rVert^4} g_i^T \mathrm{Var}(\epsilon) g_i\\
&=\frac{\lVert g_{i}\rVert^2 }{\lVert g_{i}\rVert^4} \sigma^2 \\
&=\frac{\sigma^2}{\lVert g_{i}\rVert^2 } \label{v_rewrite}.
\end{align}
$$

where we have suppressed $k$, the study-number subscript.


Combining $(\ref{hat_beta_as_y})$ and $(\ref{v_rewrite})$ implies that 


$$
\begin{align}
\hat\beta_i&=\frac{ g_i^T  y}{\lVert g_i \rVert^2}\\
&=\frac{ g_i ^T  y}{\sigma^2} V_i \label{beta_rewrite}
\end{align}
$$

## Gaussian integral

The following Gaussian integral will be useful below

$$
\begin{align}
&\int_\mathbb{R} \exp \left(a\beta - b \frac{\beta^2}{2} \right)\mathcal{N}(\beta;0,\omega^2)d\beta\\
&=(1+b\omega^2)^{-\frac{1}{2}} \exp \left( \frac{a^2\omega^2}{2(1+b\omega^2)} \right) \label{gaussian_integral}
\end{align}
$$

It can be proved by standard integration techniques.


## Bayes Factor

As the name suggests, a central quantity in the study of Bayes factor colocalization is the Bayes factor.  Suppressing the study index $k$ for now, the Bayes factor for variant $i$ is defined as


$$
\begin{align}
BF(i):=\frac{p(y|S=i)}{p(y|S=0)}
\end{align}
$$



where $p$ denotes probability density, and $\{S=i\}$ is the event that $i$ is the sole causal variant, while $\{S=0\}$ is the event that there are no causal variants.  Note that both these events are subsets of the event $\mathcal{A}$ defined above.

Define the quantities

$$
\begin{align}
r_i&:=\frac{\omega^2}{\omega^2+V_i}\\
z_i&:=\frac{\hat\beta_i}{\sqrt{V_i}}.
\end{align}
$$

The following result is key:

$$
\begin{align}
BF(i)&=\sqrt{1-r_i}\exp \left( \frac{r_i z_i^2}{2} \right). \label{bf_formula}
\end{align}
$$


### Proof of result



To prove this, first note that by $(\ref{dg_model})$ we have:

$$
\begin{align}
y | \{S=0,\beta_i \} &\sim \mathcal{N}(g_i \beta_i, \sigma^2 I)\\
y | \{S=0 \} &\sim \mathcal{N}(0,\sigma^2 I).
\end{align}
$$


Now take the ratio of the densities of the two distributions.  By the formula for the standard normal density, we get


$$
\begin{align}
&\exp\left( -\frac{1}{2\sigma^2}( \lVert  y -  g_i \beta_i\rVert^2 -  \lVert  y \rVert^2)  \right)\\
&=\exp\left( -\frac{1}{2\sigma^2}( \lVert y \rVert^2 - 2\beta_i y^T  g_i + \beta_i^2\lVert  g_i \rVert^2 -  \lVert  y \rVert^2)  \right)\\
&=\exp\left( -\frac{1}{2\sigma^2}( \beta_i^2\lVert  g_i \rVert^2 - 2\beta_i y^T  g_i )  \right)\\
&=\exp \left( \frac{\beta_i}{\sigma^2} y^T  g_i- \beta_i^2\frac{\lVert g_i \rVert^2}{2\sigma^2} \right)\\
&=  \exp \left( \beta_i \hat \beta_i \sigma^2 \frac{1}{V_i\sigma^2} -\beta_i^2 \frac{1}{2V_i}\right) & \text{$g_i^Ty=\sigma^2\hat\beta_i/V_i$, $V_i=\sigma^2/\lVert g_i \rVert^2$ by (\ref{v_rewrite},\ref{beta_rewrite})  }
\end{align}
$$


To produce an expression for the Bayes factor, we need to integrate the above over all possible values of $\beta_i$, weighting by the prior on $\beta_i$ from $(\ref{effect_prior})$. We can apply the Gaussian integral from $(\ref{gaussian_integral})$ with

$$
\begin{align}
a&=\frac{\hat\beta_i}{V_i}\\
b&=\frac{1}{V_i}
\end{align}
$$

Thus, we have

$$
\begin{align}
BF(i)&=(1+\frac{\omega^2}{V_i})^{-\frac{1}{2}}\exp \left( \frac{\hat\beta_i^2\omega^2 /V_i^2  }{2(1+\omega^2/V_i)}  \right)
\end{align}
$$

Note that

$$
\begin{align}
&(1+\frac{\omega^2}{V_i})^{-\frac{1}{2}}\\
&=(V_i + \omega^2)^{-\frac{1}{2}} V_i^{\frac{1}{2}}\\
&=\sqrt{\frac{V_i}{V_i+\omega^2}}\\
&=\sqrt{1-r_i}
\end{align}
$$

and

$$
\begin{align}
&\frac{\hat\beta_i^2\omega^2 /V_i^2  }{2(1+\omega^2/V_i)} \\
&=\frac{\hat\beta_i^2\omega^2 /V_i  }{2(1+\omega^2)}\\
&=r_iz_i^2/2.
\end{align}
$$


Combining the above, 


$$
\begin{align}
BF(i)&=\sqrt{1-r_i}\exp \left(r_iz_i^2/2 \right)
\end{align}
$$

as desired




## Interpreting the Bayes Factor

The plot below shows the relationship between the p value of a GWAS variant and the Bayes factor given by $(\ref{bf_formula})$ for a few different values of $\hat\beta$.

{{
static_img_embed("docs/_figs/coloc_bf_vs_pvalue_diagram.svg",alt="image illustrating relationship between p values and Bayes factors", width="100%")
}}


Notable points from the plot:

- The ratio of $\log\mathrm{BF}$ to $-\log p$ approaches 1 as sample size grows.
- However,  $\log\mathrm{BF}$ is not monotonic in $-\log p$.  Initially, $BF$ actually declines as $p$ shrinks.  This effect can be understood as follows: when the data provides evidence against the alternative hypothesis, the alternative hypothesis is more likely at a small sample size (when the data may be unreliable) than at a moderate sample size.
- $\mathrm{BF}$ is not monotonic in $\hat\beta$.  This can be understood as an effect of the prior.  Very large values of $\hat\beta$ are downweighted by the prior.

## Posterior main result

Next, we are interested in how observing the data affects the probability of the hypotheses. 

Define the following quantities

$$
\begin{align}
L_1 &:= \sum_{i=1}^Q B_1(i)\\
L_2 &:= \sum_{i=1}^Q B_2(i)\\
L_{1,2} &:= \sum_{i=1}^Q B_1(i) B_2(i)
\end{align}
$$

Let $D:=(y_1,y_2)$ denote the observed phenotypic data.

Our main result follows.


$$
\begin{align}
P(H_h|D,\mathcal{A})&=\frac{w_h}{\sum_{l=0}^4w_l}
\end{align}
$$

where 

$$
\begin{align}
w_0&:=1\\
w_1&:=\rho_1 L_1\\
w_2&:=\rho_2 L_2\\
w_3&:= \rho_1\rho_2(L_1L_2 -L_{1,2})\\
w_4&:= \rho_{1,2}L_{1,2}
\end{align}
$$


## Proof of main result

First, let $E$ denote any event whose intersection with $\mathcal{A}$ has nonzero probability. We have:


$$
\begin{align}
&P(E|D,\mathcal{A})\\%\frac{P(S|\mathcal{A})}{P(S^0|\mathcal{A})}
&=\frac{P(E\cap \mathcal{A}|D)}{P(\mathcal{A}|D)} & \text{Def of cond prob}\\
&=\frac{p(E\cap \mathcal{A}\cap D)/p(D)}{p(\mathcal{A}\cap D)/p(D)     } & \text{Density ratio} \\
&=\frac{p(E\cap \mathcal{A}\cap D)P(E\cap A)/(p(D)P(E\cap A))}{p(\mathcal{A}\cap D)P(\mathcal{A})/(p(D)P(\mathcal{A}))     } & \text{Multiply and divide}\\
&=\frac{p(D| E, \mathcal{A})P(E\cap A)}{p( D|\mathcal{A})P(\mathcal{A})     }\\
&=\frac{p(D| E, \mathcal{A})P(E| A)}{p( D|\mathcal{A})     } \label{e_prob_breakdown}
\end{align}
$$


Let $S$ denote the random variable whose value corresponds to the one of the $(Q+1)^2$ configurations that describes the true causal structure.  Note that $S$ is only defined on the event $\mathcal{A}$.  Now, apply $(\ref{e_prob_breakdown})$ with the event $E$ equal to $S=s$.


$$
\begin{align}
P(S=s|D,\mathcal{A})&=\frac{p(D|S=s) P(S=s|\mathcal{A})}{p(D|\mathcal{A}|)} \label{s_prob}
\end{align}
$$

Now, we break down the denominator in $(\ref{s_prob})$.

$$
\begin{align}
p(D|\mathcal{A})&=\frac{p(D\cap \mathcal{A})}{P(\mathcal{A})}\\
&=\sum_{s'}\frac{p(D\cap \mathcal{A}\cap\{S=s'\} )}{P(\mathcal{A})}\\
&=\sum_{s'}\frac{p(D\cap \mathcal{A}\cap\{S=s'\} )}{P(\mathcal{A})}\frac{P(\mathcal{A} \cap \{S=s' \})}{P(\mathcal{A} \cap S=s')}\\
&=\sum_{s'} p(D| \mathcal{A},\{S=s' \})P(\{S=s' \}|\mathcal{A})\\
&=\sum_{s'} p(D| \mathcal{A})P(S=s' |\mathcal{A})\\
\end{align}
$$

where we have used the fact that the $(Q+1)^2$ configurations partition $\mathcal{A}$.

In the next step, we divide both the numerator and the denominator by $P(S=S^0|\mathcal{A})p(D|S=S^0)$.


This produces,


$$
\begin{align}
&P(\{ S=s \} |D,\mathcal{A})\\
&=\frac{p(D|S=s)P(S=s|\mathcal{A})}{p(D|\mathcal{A})}\\
&=\frac{p(D|S=s)P(S=s|\mathcal{A})}{\sum_{s'} p(D| S=s')P(S=s' |\mathcal{A})}\\
&=\frac{(p(D|S=s)P(S=s|\mathcal{A})/(P(S=S^0|\mathcal{A})p(D|S=S^0)))}{\sum_{s'} p(D| S=S')P(S=s' |\mathcal{A})/(P(S=S^0|\mathcal{A})p(D|S=S^0))}\\
&=\frac{p(D|S=s)P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})p(D|S=S^0)}\frac{P(S=S^0|\mathcal{A})p(D|S=S^0) }{\sum_{s'} p(D| S=s')P(S=s' |\mathcal{A})}
\\
&=\frac{1}{K}\frac{p(D|S=s)P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})p(D|S=S^0)}\\
&=\frac{1}{K}\frac{P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})}\frac{p(D|S=s)}{p(D|S=S^0)} \label{conf_prob}
\end{align}
$$

Where we have defined $1/K:=\frac{P(S=S^0|\mathcal{A})p(D|S=S^0) }{\sum_{s'} p(D| S=s')P(S=s' |\mathcal{A})}$.

Note that in $\ref{unconditional_prob}$ we have already derived an expression for $\frac{P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})}$.

It remains to derive an expression for $\frac{p(D|S=s)}{p(D|S=S^0)}$.

Note that by our assumption of the conditional independence of the two GWAS, we have

$$
\begin{align}
p(D|S=s)&=p(D_1|S_1=s_1) p(D_2|S_2=s_2)\\
\end{align}
$$

Thus $(\ref{conf_prob})$ becomes

$$
\begin{align}
&P(\{ S=s \} |D,\mathcal{A})\\
&=\frac{1}{K}\frac{P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})}B_1(s_1)B_2(S_2).
\end{align}
$$

We are now in a position to compute the posterior probabilities

Since each hypothesis is a disjoint union of configurations, we have

$$
\begin{align}
&P(H_h|D,\mathcal{A})\\
&=\sum_{s\in\mathcal{S}_h}P(S=s|D,\mathcal{A})\\
&=\sum_{s\in\mathcal{S}_h} \frac{1}{K}\frac{P(S=s|\mathcal{A})}{P(S=S^0|\mathcal{A})}B_1(s_1)B_2(s_2)\\
&=\frac{1}{K} \rho^h  \sum_{s\in\mathcal{S}_h} B_1(s_1)B_2(s_2)\label{posterior_prob_1}
\end{align}
$$

where 



$$
\begin{align}
\rho^h&:=\begin{cases}
1 & h=0\\
\rho_1 & h=1\\
\rho_2 & h=1\\
\rho_1\rho_2 & h=3\\
\rho_{1,2} & h=4
\end{cases}
\end{align}
$$


Now let us consider $(\ref{posterior_prob_1})$ for each of the possible values of $h$.

For $h=0$, we have


$$
\begin{align}
&P(H_0|D,\mathcal{A})\\
&=\frac{1}{K} \sum_{s\in\mathcal{S}_0} B_1(s_1)B_2(s_2)\\
&=\frac{1}{K}
&=\frac{1}{K} w_0.
\end{align}
$$

For $h=1$, we have

$$
\begin{align}
&P(H_1|D,\mathcal{A})\\
&=\frac{1}{K}\rho_1 \sum_{s\in\mathcal{S}_1} B_1(s_1)B_2(s_2)\\
&=\frac{1}{K}\rho_1 \sum_{1\le s_1 \le Q} B_1(s_1)\\
&=\frac{1}{K}\rho_1 L_1\\
&=\frac{1}{K} w_1.
\end{align}
$$

For $h=2$, we have

$$
\begin{align}
&P(H_2|D,\mathcal{A})\\
&=\frac{1}{K}\rho_2 \sum_{s\in\mathcal{S}_2} B_1(s_1)B_2(s_2)\\
&=\frac{1}{K}\rho_2 \sum_{1\le s_2 \le Q} B_2(s_2)\\
&=\frac{1}{K}\rho_2 L_2\\
&=\frac{1}{K} w_2.
\end{align}
$$


For $h=3$, we have


$$
\begin{align}
&P(H_3|D,\mathcal{A})\\
&=\frac{1}{K}\rho_1\rho_2 \sum_{s\in\mathcal{S}_3} B_1(s_1)B_2(s_2)\\
&=\frac{1}{K}\rho_1 \rho_2 \sum_{1\le s_1,s_2 \le Q, s_1\ne s_2} B_1(s_1) B_2(s_2)\\
&=\frac{1}{K}\rho_1 \rho_2 \left( \sum_{1\le s_1,s_2 \le Q} B_1(s_1) B_2(s_2) - \sum_{1\le s \le Q}B_1(s)B_2(s) \right)\\
&=\frac{1}{K}\rho_1\rho_2 (L_1L_2 - L_{1,2})\\
&=\frac{1}{K} w_3.
\end{align}
$$

Finally, for $h=4$, we have



$$
\begin{align}
&P(H_3|D,\mathcal{A})\\
&=\frac{1}{K}\rho_{12} \sum_{s\in\mathcal{S}_4} B_1(s_1)B_2(s_2)\\
&=\frac{1}{K}\rho_{12} \sum_{1\le s \le Q} B_1(s)B_2(s)\\
&=\frac{1}{K}\rho_{12} L_{1,2}\\
&=\frac{1}{K} w_4
\end{align}
$$


Now, let us study $K$.

$$
\begin{align}
K&= \sum_{s'}\frac{p(D|S=s')}{P(D|S=S^0)}\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})}\\
&= \sum_{s'}B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})}\\
&= \sum_{s'\in H_0} B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})} + \sum_{s'\in H_1} B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})} \\
&+ \sum_{s'\in H_2} B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})} + \sum_{s'\in H_3} B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})} \\
&+ \sum_{s'\in H_4} B_1(s'_1)B_2(S'_2)\frac{P(S=s'|\mathcal{A})}{P(S=S^0|\mathcal{A})}\\
&=w_1+w_2+w_3+w_4
\end{align}
$$


Thus we have


$$
\begin{align}
P(H_h|D,\mathcal{A})&=\frac{w_h}{\sum_{l=0}^4w_l}
\end{align}
$$

as desired




## Key Quantities

The following key quantities are helpful in obtaining an intuitive understanding of Bayes factor colocalization.

$$
\begin{align}
\pi_k(i)&:=\frac{B_k(i)}{L_k} & i\in\{1,\ldots,Q\},k\in\{1,2\}\label{quantity_pi}\\
a_k&:=\frac{\rho_kL_K}{1+\rho_kL_k}&k\in\{1,2\} \label{quantity_a}\\
C&:=\sum_{i=1}^Q \pi_1(i) \pi_2(i) \label{quantity_C}\\
\kappa&:=\frac{\rho_{12}}{\rho_1\rho_2} \label{quantity_kappa}
\end{align}
$$

Let us discuss them one by one.


First is $\pi_1,\pi_2$.  These are fine-mapping posteriors under the single-causal-variant assumption. That is, $\pi_1(i)$ is the probability that variant $i$ is causal, given the data and the assumption that trait 1 has exactly 1 causal variant. We have


$$
\begin{align}
&P(S_k=i|\mathcal{A},S_k>0,y_k)\\
&=\frac{P(S_k=i|\mathcal{A},y_k)}{P(S_k>0|\mathcal{A},y_k)}\\
&=\frac{P(S_k=i|\mathcal{A},y_k)}{\sum_{j=1}^Q P(S_k=j|\mathcal{A},y_k)}\\
&=\frac{p(y_k|S_k=i,\mathcal{A})\frac{P(S_k=i|\mathcal{A})}{p(y_k|\mathcal{A})} }{\sum_{j=1}^Qp(y_k|S_k=j,\mathcal{A})\frac{P(S_k=j|\mathcal{A})}{p(y_k|\mathcal{A})} }& \text{Bayes theorem}\\
&=\frac{p(y_k|S_k=i,\mathcal{A}){P(S_k=i|\mathcal{A})}}{\sum_{j=1}^Qp(y_k|S_k=j,\mathcal{A}){P(S_k=j|\mathcal{A})} }\\
&=\frac{p(y_k|S_k=i,\mathcal{A})}{\sum_{j=1}^Qp(y_k|S_k=j,\mathcal{A}) }& \text{Constant prior}\\
&=\frac{p(y_k|S_k=i,\mathcal{A})/p(y_k|S_k=0,\mathcal{A})}{\sum_{j=1}^Qp(y_k|S_k=j,\mathcal{A})/p(y_k|S_k=0,\mathcal{A}) }\\
&=\frac{B_k(i)}{L_k}\\
&=\pi_k(i).
\end{align}
$$


Next is $a_k$, the probability that trait $k$ has a causal variant, based only on data from trait $k$. We have


$$
\begin{align}
&P(S_k>0|\mathcal{A}, y_k)\\
&=P(S_k>0 |\mathcal{A}_k, y_k)\\
&=\frac{P(S_k>0 \cap \mathcal{A}_k|y_k)}{P(\mathcal{A}_k| y_k)}\\
&=\frac{P(S_k>0|y_k)}{P(\mathcal{A}_k| y_k)}\\
&=\frac{\sum_{j=1}^Q P(S_k=j|y_k)  }{\sum_{j=0}^QP(S_k=j|y_k)}\\
&=\frac{\sum_{j=1}^Qp(y_k|S_k=j)\frac{P(S_k=j)}{p(y_k)}}{\sum_{j=0}^Qp(y_k|S_k=j)\frac{P(S_k=j)}{p(y_k)}}& \text{Bayes}\\
&=\frac{\sum_{j=1}^Qp(y_k|S_k=j){P(S_k=j)}}{\sum_{j=0}^Qp(y_k|S_k=j){P(S_k=j)}}\\
&=\frac{\frac{\sum_{j=1}^Qp(y_k|S_k=j){P(S_k=j)}}{p(y_k|S_k=0)P(S_k=0)}}{\frac{\sum_{j=0}^Qp(y_k|S_k=j){P(S_k=j)}}{p(y_k|S_k=0)P(S_k=0)}}\\
&=\frac{\sum_{j=1}^Q B_k(j)\rho_k}{1+\sum_{j=1}^Q B_k(j)\rho_k}\\
&=\frac{\rho_kL_k}{1+\rho_kL_k}\\
&=a_k.
\end{align}
$$


Next is $C$, which is the probability that independent draws from the fine mapping posteriors coincide.  We have


$$
\begin{align}
&\sum_{j=1}^QP(S_1=j|\mathcal{A},y_1,S_1>0)P(S_2=j|\mathcal{A},y_2,S_2>0)\\
&=\sum_{j=1}^Q \pi_1(j)\pi_2(j)\\
&=C.
\end{align}
$$

$C$ has the alternative representation

$$
\begin{align}
C&=\sum_{j=1}^Q \pi_1(j)\pi_2(j)\\
&=\sum_{j=1}^Q\frac{B_1(j)B_2(j)}{L_1L_2}\\
&=\frac{L_{12}}{L_1L_2}.
\end{align}
$$



Lastly, to understand $\kappa$, let $q_1$ denote the event that a given variant is causal for trait 1, let $q_2$ denote the event that the same  variant is causal for trait 2, and consider the following ratio of prior odds


$$
\begin{align}
&\frac{P(q_2|q_1)/P(\lnot q_2|q_1)}{P(q_2|\lnot q_1)/P(\lnot q_2| \lnot q_1)}\\
&=\frac{  \frac{p_{12}/(p_{12}+p_1)}{p_1/(p_{12}+p_1)}  }{\frac{p_2/(p_2+p_0)}{p_0/(p_{2+p_0})}}\\
&=\frac{p_{12}/p_1}{p_2/p_0}\\
&=\frac{p_{12}p_0}{p_2p_1}\\
&=\frac{\rho_{12}}{\rho_1\rho_2}\\
&=\kappa
\end{align}
$$

Thus $\kappa$ can be understood as the enrichment in the odds of a variant being causal for trait 2 as a consequence of it being causal for trait 1[^reverse].



## Result on posterior probability as a function of key quantities


Next we will express the posterior probability of the hypotheses as a function of the key quantities defined in $(\ref{quantity_pi}),(\ref{quantity_a}),(\ref{quantity_C}), and (\ref{quantity_kappa})$.  


First define,


$$
\begin{align}
T&:= 1+(\kappa-1)Ca_1a_2.
\end{align}
$$


The key results are:


$$
\begin{align}
P(H_0|D,\mathcal{A}) &= \frac{(1-a_1)(1-a_2)}{T}\\
P(H_1|D,\mathcal{A}) &= \frac{a_1(1-a_2)}{T}\\
P(H_2|D,\mathcal{A}) &= \frac{(1-a_1)a_2}{T}\\
P(H_3|D,\mathcal{A}) &= \frac{a_1a_2(1-C)}{T}\\
P(H_4|D,\mathcal{A}) &= \frac{\kappa a_1a_2C}{T}.\\
\end{align}
$$



## Proof of result

We first compute the sume of the $w_k$.


$$
\begin{align}
&\sum_{k=0}^4 w_k\\
&=1+\rho_1L_1+\rho_2L_2+\rho_1\rho_2(L_{1}L_2-L_{12})+\rho_{12}L_{12}\\
&=(1+\rho_1L_1)(1+\rho_2L_2)+(\rho_{12}-\rho_1\rho_2)L_{12}
\end{align}
$$


Now divide this sum by $(1+\rho_1L_1)(1+\rho_2L_2)$.


This produces:


$$
\begin{align}
&\frac{\sum_{k=0}^4 w_k}{(1+\rho_1L_1)(1+\rho_2L_2)}\\
&=1+\frac{(\rho_{12}-\rho_1\rho_2)L_{12}}{(1+\rho_1L_1)(1+\rho_2L_2)}\\
&=1+\frac{(\rho_{12}-\rho_1\rho_2)CL_1L_2}{(1+\rho_1L_1)(1+\rho_2L_2)}& \text{Since }L_{12}=CL_1L_2\\
&=1+ \frac{\rho_{12}CL_1L_2}{(1+\rho_1L_1)(1+\rho_2L_2)}-Ca_1a_2& \text{def }a_1,a_2\\
&=1+ \frac{\kappa\rho_1\rho_2CL_1L_2}{(1+\rho_1L_1)(1+\rho_2L_2)}-Ca_1a_2& \text{def }\kappa\\
&=1+(\kappa-1)Ca_1a_2\\
&=: T.
\end{align}
$$




to be continued.

[^reverse]: Or the reverse, since odds ratios are symmetric
