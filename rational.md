# What can this witness format represent?

For this score in the tensor product model, any finite pure-state strategy on local spaces of dimension at most d can be matched to any positive score tolerance by witnesses of local dimension at most 4d. The bit length of the entries can grow as the tolerance shrinks. The claim concerns representability, not search time.

## 1. Reduce to a real diagonal state

A mixed state gives a weighted average of scores on pure states, so for maximizing the score choose a component scoring at least that average. The approximation below matches the chosen pure component. Express it in Schmidt bases with real nonnegative coefficients sᵢ, padding the smaller space with zeros.

To remove complex entries, replace each scalar z of each Alice effect with the two by two block

    R(z) = [ Re z   −Im z ]
           [ Im z    Re z ]

and each Bob scalar w with R(conjugate w). Duplicate each sᵢ into two coefficients sᵢ/√2. This representation preserves positivity and the identity, as it represents complex matrix action on real and imaginary parts. The entrywise inner product of the two blocks is 2 Re(zw). Thus the new joint probability is exactly the real part of the old probability, which already was real. Using identity effects proves the same for marginals. We now have real symmetric effects in dimension 2d.

## 2. Turn each effect into a projector

For a real symmetric effect E define H as the positive square root of E(I−E). It commutes with E by diagonalization. Use the two by two block matrix

    P = [ E   H   ]
        [ H   I−E ].

Direct multiplication gives P²=P. Pad the state with zeros on the extra coordinates so that only the top-left blocks contribute. All settings on a side can use the same extra space because each trial selects one setting. Local dimension is now at most 4d.

## 3. Make the witness rational

Write each projector as the projection onto the columns of an orthonormal real matrix U. Approximate U by a rational matrix V. Close enough, V has full column rank. The matrix

    Q = V (VᵀV)⁻¹ Vᵀ

is an exact rational symmetric projector, and tends to the target projector by continuity of inversion at the identity. Use zero directly for a rank-zero projector. Approximate the state coefficients by rationals and clear denominators. The checker normalizes through the integer sum of squares.

For a concrete error budget let each projector error in operator norm and the normalized state error in Euclidean norm be at most δ. Holding the state fixed, each marginal changes by at most δ and each joint probability by at most 2δ by expanding the difference of tensor products. Including coefficients, this costs at most (4 + 8·2)δ. Changing the state while keeping the new measurements fixed costs at most 4δ by the spectral range in [truncation.md](truncation.md) and the pure-state trace distance bound. Thus the score changes by at most 24δ. Strictly positive score margins survive sufficiently fine approximation.

## Consequence

Given a pure tensor product optimizer with discarded Schmidt weight t beyond d, the two constructions together guarantee witnesses scoring within 4t + 24δ of the optimum in local dimension at most 4d. This is an existence statement. A numerical guarantee needs actual tail and rounding bounds or an independently verified witness and upper bound. The proof uses ordinary mathematics, including limits. It does not claim to remove infinity from the proof system.
