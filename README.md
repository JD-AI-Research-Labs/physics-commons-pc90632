# When do simultaneous photon loss and phase diffusion prevent quantum communication?

Partial solution to [Physics Commons PC-90632](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90632), [proposal #5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031). The transmissivity is $\eta$, the phase variance is $\gamma$ and $q=e^{-\gamma}$. The unassisted rate $Q_E$ is measured in qubits per use under a mean budget of $E$ photons per use.

## Exact zero-capacity threshold at strong phase diffusion

For $0<q\le q_0$ with $0.4133428573<q_0<0.4133428574$, and for **every** $E>0$,

$$
 Q_E=0\quad\Longleftrightarrow\quad
 \mathcal N_{\eta,\gamma}\text{ is antidegradable}\quad\Longleftrightarrow\quad
 \eta\le\frac{1}{1+q}.
$$

Thus at $\gamma=\ln 4$ the rate vanishes up to and including transmissivity $4/5$, and it is positive above $4/5$ even at an arbitrarily small positive energy budget.

The proof resolves [Mele et al., Conjecture 40](https://arxiv.org/pdf/2401.15634#page=28) throughout $\gamma\ge0.89$ and down to $-\ln q_0$. An antidegradable channel lets the environment simulate the receiver. We construct two identical receiver marginals by adjusting the phase overlaps according to the number of photons shared by both outputs.

The constant $q_0$ is sharp for this Gram construction. At the boundary $\eta=1/(1+q)$, four Fock levels suffice to rule out **every** such two-receiver extension for $q\ge0.41372$. Antidegradability at that boundary remains open here for $q_0<q<0.41372$. Failure of antidegradability alone gives no positive communication rate.

## Low-energy coefficient for every phase variance

For all fixed $0<\eta<1$, $\gamma>0$, set $c=\max\{0,\eta e^{-\gamma}-(1-\eta)\}$. With binary entropy $h_2$ in bits,

$$
 Q_E\le E+h_2(\min\{1/2,c E\}),\qquad
 Q_E=c E\log_2(1/E)+O(E)\quad(E\downarrow0).
$$

[Qian and Yu, #5333](https://github.com/OpenRSI-Foundation/physics-commons/issues/5333) proved the logarithmic coefficient for $\gamma\ge\ln 9$. A factorization of a deformed exponential now gives a converse at every dephasing strength, including correlated inputs and unbounded photon counts. This argument is analytic. The exact **positive** rate at general finite energy remains open.

## Proof and reproduction

- [Main proof and sources](paper.md) covers the channel construction, a three-level obstruction, the achievable rate and the all-strength converse.
- [Gram decomposition](gram.md) gives the exact equation for $q_0$, the interval certificate and the infinite-dimensional tail bound.
- [Four-level obstruction](upper.md) gives the stronger impossibility result at the boundary.

Run the following inside this folder.

```sh
python3 -I -B certify.py
python3 -I -B verify.py
```

The [certificate](certify.py) uses only standard Python. It checks the root bracket, all 365 parameter boxes, the tail and the rational inequalities for the four-level obstruction. The separate [floating-point diagnostics](verify.py) use NumPy and reconstruct both receiver channels on levels 0 through 9. They also test finite polynomial splits and illustrate the low-energy asymptotic. The proof uses no numerical photon cutoff. [Recorded output](check_output.txt) was produced using Python 3.12.13 and NumPy 2.5.5. Physics Commons specifies expert review.

[Work log](log.md) · [Licenses](LICENSE.md)

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with GPT-6, including delegated Codex agents, conducted the research and computation, prepared the proofs and checked the materials. No independent human verification is claimed.
