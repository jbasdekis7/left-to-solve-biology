# A cubic remainder for the finite-cluster exponential rate

Use the hypotheses and notation of [the quadratic rate theorem](QUADRATIC.md). The error term in (2) there can be replaced by $O(|r_p|^3)$ and the one in (3) by $O(\epsilon)$, with the same uniformity. In particular
$$
 \boxed{\displaystyle
 \mathcal I_p=\frac{r_p^2}{2v_p M_p}+O(|r_p|^3).}
$$
We use [the exponential convergence and Poisson equation](networks/EXPONENTIAL.md) in place of finite-time averaging. The issue is that the operator inverse in the correction has only an averaged exponential bound on its changes.

## 1. Corrected generator

Work on a compact neighborhood of the zero-growth point satisfying the strict norm hypothesis (1) in that proof. With the notation for $F_{k,s},P(k,s),\mathcal D_s$ of the quadratic proof, take
$$
 g_{k,s}=\tfrac12 k^2 R_{\Gamma_p}+s R_{C_p},\qquad
 f_{k,s}=\exp(\epsilon k h+\epsilon^2 g_{k,s}).
$$
Here $k$ can be complex, $\epsilon>0$, $s$ is real, and $k,s,\beta=r_p/\epsilon$ range over bounded sets. The two functions in the Poisson equation have bounded one-site changes and satisfy the hypotheses by [the moving-parameter proof](networks/WINDOW.md). Thus $|g_{k,s}|\le C h$ and
$$
 G_p g_{k,s}=r_p g_{k,s}-F_{k,s}
                   +(\tfrac12 k^2 v_p+s M_p)h .
$$
For every state put $d_e=\Delta_e g_{k,s}+sa$. By (10) of [the exponential estimate](networks/EXPONENTIAL.md) and Cauchy–Schwarz,
$$
 \sum_e q_e^p(A)\exp(\sigma |d_e|)\le C |A|
$$
for some fixed $\sigma>0$.


Expand $\exp(\epsilon k\Delta_e h+\epsilon^2 d_e)$ through
$$
 1+\epsilon k\Delta_e h+\epsilon^2(d_e+\tfrac12 k^2(\Delta_e h)^2).
$$
Since $|\Delta_e h|\le1$, the absolute remainder is bounded by $C\epsilon^3(1+|d_e|)^3e^{\epsilon^2|d_e|}$. For sufficiently small $\epsilon$ summing against the rates costs $O(\epsilon^3 h)$, using $h\ge\alpha N$. With the holding-time reward included and $r_p g_{k,s}=O(\epsilon h)$ this gives
$$
 \frac{\mathcal D_s f_{k,s}(A)}
      {\epsilon^2 h(A)f_{k,s}(A)}
 =P(k,s)+O(\epsilon)
$$
uniformly on nonempty finite sets.

## 2. Signs and the bounded band

For the two real tests in Section 4 of the quadratic proof use $E=\epsilon$. Their exponent ordering holds since each correction is $O(h)$ and their leading exponents differ by $2C_3\epsilon^2 h$. The generator signs follow as there, and the update-kernel comparison yields (3) with an $O(\epsilon)$ error. For the lower bound on the moment boundary use $k_0=-\beta/v_p$ and $\Delta=M_p(s-s_*)<-C_4\epsilon$ to give the same finiteness test.

For $\Delta>C_4\epsilon$, again use $\omega=\sqrt{\Delta/v_p}$, $k=k_0+i\omega$, $\psi=\omega\epsilon h$ and
$$
 f=\operatorname{Re} f_{k,s}+\tfrac12 f_{k_0,s},\qquad
 F=1_{\{\pi\le\psi\le3\pi\}}\max(f,0).
$$
Only on this band do we need the sign estimate. There
$$
 \frac{f_{k,s}}{f_{k_0,s}}=
 e^{i\psi}\exp\!\left(\epsilon^2(i k_0\omega-\omega^2/2)R_{\Gamma_p}\right)
 =e^{i\psi}(1+O(\epsilon))
$$
uniformly even as $\omega$ tends to zero, since $|R_{\Gamma_p}|\le C h$. With $P(k,s)=\Delta/2$ real we get on the band
$$
 \frac{\mathcal D_s f}{\epsilon^2 h}
 \ge \tfrac12\Delta f+(\tfrac14\Delta-C_5\epsilon) f_{k_0,s}.
$$
This uses only a constant bound on the modulus ratio in the band. The phase estimate keeps $f$ negative near both band endpoints and positive near the middle. Hence every update from $\{F>0\}$ stays in the band by $|\Delta_e\psi|\le\omega\epsilon$, and $T_s F\ge F$ there and everywhere else by positivity. This is the bounded nonzero test required by Section 5 of the quadratic proof. The same completion by consecutive recoveries proves divergence, also for first return updates in the setting of that section. Taking $\epsilon=|r_p|$ for $r_p\ne0$ establishes the cubic remainder. No claim of a third-order Taylor coefficient is needed.
