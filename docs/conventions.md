# Conventions

## Spacetime

- Signature (−, +, +, +). Units G = c = 1; the coupling in Einstein's equations is κ = 8π.
- Coordinates are ordered with time first: position 1 is t.
- Orientation: the symbol ε with ε_0123 = −1 in four dimensions and ε_123 = +1 on a slice.
- Lapse α = (−g^tt)^(−1/2), unit normal n_μ = (−α, 0, 0, 0), shift β^i = −α n^i, √γ = √(−g)/α.
- The tetrad is adapted to the slicing: its first one-form is α dt, and the first vector is n. The other three legs are tangent to the slice.

## Arrays

`tet["ADown"][[a, mu]]` holds the one-forms and `tet["AUp"][[mu, a]]` the vectors. A field is a 4 × 3 array `[[label, slot]]`: the label
0, 1, 2, 3 of the one-form stands at position 1, 2, 3, 4, and the slots are the three spatial legs of the tetrad. `Rho` has one entry for each label,
and `S[[label, slot]]` is s with the spatial slot as upper index. Labels are never raised or lowered, and a sum over a label is a plain sum.

## Fields

$$
F^{\hat a}=\mathrm d\theta^{\hat a},\qquad
E^{\hat a}{}_{\mu}=F^{\hat a}{}_{\mu\nu}\,n^{\nu},\qquad
B^{\hat a}{}_{\mu}=(\star F^{\hat a})_{\mu\nu}\,n^{\nu}
$$

The Hodge dual contracts the form with the first indices of the volume form. D and H follow from E and B:

$$
D^{\hat 0}{}_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat j\hat k},\qquad
D^{\hat k}{}_{\hat i}=-\tfrac12\left(E^{\hat k}{}_{\hat i}+E^{\hat i}{}_{\hat k}\right)+\delta^{\hat k}_{\hat i}E^{\hat l}{}_{\hat l}
$$

$$
H^{\hat 0}{}_{\hat i}=\tfrac12\epsilon_{\hat i\hat j\hat k}E^{\hat j\hat k},\qquad
H^{\hat k}{}_{\hat i}=-B^{\hat i}{}_{\hat k}+\tfrac12\delta^{\hat k}_{\hat i}B^{\hat l}{}_{\hat l}+\epsilon_{\hat k\hat i\hat l}E^{\hat 0}{}_{\hat l}
$$

`DGREMNesterWitten` computes D and H a second time, from the spin connection alone.

## Sources

With a plain sum over the label a and over repeated spatial indices:

$$
\rho_{\hat 0}=-\tfrac12\left(E\cdot D+B\cdot H\right),\qquad
\rho_{\hat i}=-\epsilon_{\hat i\hat j\hat k}B^{\hat a}{}_{\hat j}D^{\hat a}{}_{\hat k},\qquad
s^{\hat i}{}_{\hat 0}=\epsilon_{\hat i\hat j\hat k}E^{\hat a}{}_{\hat j}H^{\hat a}{}_{\hat k}
$$

$$
s^{\hat i}{}_{\hat j}=E^{\hat a}{}_{\hat j}D^{\hat a}{}_{\hat i}+B^{\hat a}{}_{\hat i}H^{\hat a}{}_{\hat j}-\tfrac12\delta_{\hat i\hat j}\left(E\cdot D+B\cdot H\right)
$$

The weighted forms are q = √γ ρ and j = √γ s. The Gauss law reads

$$
\partial_i\left(\sqrt\gamma\,D^{\hat a i}\right)=\sqrt\gamma\left(\rho_{\hat a}+8\pi P_{\hat a}\right),\qquad P_{\hat a}=n_\mu T^{\mu}{}_{\hat a}
$$

and Ampère's law

$$
\partial_t\left(\sqrt\gamma\,D^{\hat a k}\right)-\partial_i\left[\alpha\,\epsilon^{kij}H^{\hat a}{}_{j}+\sqrt\gamma\left(\beta^iD^{\hat a k}-\beta^kD^{\hat a i}\right)\right]
=\sqrt\gamma\left[\alpha s^k{}_{\hat a}+\beta^k\rho_{\hat a}+8\pi\left(\alpha S^k{}_{\hat a}+\beta^kP_{\hat a}\right)\right]
$$

## Remarks for users

- An index is raised with the full inverse tetrad, D^{a i} = Σ_j e_j^i D^a_j. Division by the root of a diagonal element of the metric is wrong as soon as the
  spatial tetrad is not diagonal, as in the Doran slicing of Kerr.
- Signs of B, H, and of the terms with ε change together with the orientation. Compare the orientation first when a formula seems to differ from another text.
- The coefficients used here are those for which both routes to D and H agree; the tests check this.
