# What does cutting the state down cost?

Use the score and yes/no convention in the README. This argument concerns the ordinary tensor product model. Its input is a specific state and measurements. It gives a sufficient dimension, with no claim to minimality.

Write a normalized pure state in Schmidt form, with weights in decreasing order,

    ψ = Σᵢ √pᵢ |i⟩|i⟩,     Σᵢ pᵢ = 1.
    t = 1 − (p₁ + ⋯ + p_d).
    φ = (Σᵢ₌₁…d √pᵢ |i⟩|i⟩) / √(1−t).

Here t is discarded probability mass, not the fraction of terms discarded. Use the first d basis vectors on each side. Compress each measurement effect E to its principal block PEP. The inequalities 0 ≤ PEP ≤ P show that this and its complement form a binary measurement on that subspace. Probabilities on φ are exactly those of the compressed strategy. This permits general binary effects, since a compression of a projector can cease to be a projector.

## A bound on the score operator

Let aᵢ and bⱼ be the yes probabilities and pᵢⱼ the joint yes probabilities. In every state the score S lies in [−3,1]. Here are explicit decompositions into nonnegative terms.

    1 − S = (b₁−p₁₁) + (a₁−p₁₂) + (a₂−p₂₁) + (a₁−p₁₃)
          + p₂₃ + (b₂−p₂₂) + (a₃−p₃₁) + (1−a₃−b₂+p₃₂)

    S + 3 = (1−a₁−b₁+p₁₁) + (1−a₂−b₂+p₂₂)
          + (1−a₁−b₃+p₁₃) + (b₃−p₂₃) + (b₂−p₃₂)
          + p₁₂ + p₂₁ + p₃₁

Each summand is one joint outcome probability. Thus for fixed measurements the self-adjoint Bell operator B satisfies −3I ≤ B ≤ I.

## An exact maximizer gives a linear error bound

Suppose ψ achieves the quantum maximum λ. For these measurements, λI−B is positive and its expectation on ψ vanishes. Hence Bψ = λψ. Since the squared overlap of φ with ψ is 1−t, write φ = √(1−t) ψ + √t η for unit η perpendicular to ψ when t > 0. The cross term vanishes, giving

    λ − S(φ) = t (λ − ⟨η|B|η⟩) ≤ (λ + 3)t ≤ 4t.

Zero discarded mass gives zero loss. In particular, a certified tail at most 1/4,000,000 suffices for accuracy 0.000001. A sharper upper bound on λ improves the factor. The same argument works for a top eigenstate of fixed measurements, relative to its own score.

Without the eigenstate assumption, a general bound is |S(ψ)−S(φ)| ≤ 4√t. Indeed, the difference of the pure-state density matrices has eigenvalues ±√t on their span, so evaluating B gives √t times a difference of two expectations in [−3,1]. The checker uses the actual compressed scores, without assuming optimality.

## What remains open in this experiment

The weights of a particular infinite optimizer are needed to turn this into a numerical dimension guarantee. Finite witnesses alone do not certify those weights. One state may be hard to compress while some other state scores just as well. A lower bound on the dimension required by **every** strategy at a specified accuracy would have to address that possibility. None of this compares the commuting-operator model to tensor products, or establishes any claim about the number of worlds.
