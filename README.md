# Gompertz MLE via Newton-Raphson

Maximum Likelihood Estimation of the Gompertz distribution parameters using a from-scratch Newton-Raphson optimizer, with Wald and bootstrap confidence intervals — implemented in R for MTH210.

---

## Overview

This project fits a **Gompertz distribution** to survival/lifetime data by maximising the log-likelihood analytically. Rather than relying on black-box optimisers (`optim`, `nlm`), the entire MLE procedure is built from first principles:

- Analytical **score function** (gradient of the log-likelihood)
- Analytical **Hessian matrix** (second derivatives)
- Custom **Newton-Raphson** iteration loop
- Uncertainty quantification via **Wald CIs** and **bootstrap CIs**

---

## The Gompertz Distribution

The Gompertz distribution with shape parameter **α > 0** and rate parameter **λ > 0** has PDF:

$$f(x; \alpha, \lambda) = \lambda e^{\alpha} \exp\!\left(\lambda x - \alpha e^{\lambda x}\right), \quad x \geq 0$$

It is widely used in survival analysis, actuarial science, and biological modelling.

---

## Methods

### 1. Score Function
Analytical partial derivatives of the log-likelihood `ℓ(α, λ | x)` with respect to `α` and `λ`.

### 2. Hessian Matrix
Analytical second-order partial derivatives, forming the 2×2 Hessian `H(α, λ)`.

### 3. Newton-Raphson Optimisation
Iterative update rule:
```
θ_new = θ - H(θ)⁻¹ · ∇ℓ(θ)
```
Convergence is declared when `max(|Δα|, |Δλ|) < 1e-8`. The full iteration history is recorded.

### 4. Standard Errors
Extracted from the **observed Fisher information matrix**:
```
Var(θ̂) ≈ [ -H(θ̂) ]⁻¹
```

### 5. Confidence Intervals
- **Wald CI**: `θ̂ ± 1.96 × SE(θ̂)`
- **Bootstrap CI**: 1000 nonparametric resamples; each resample is re-optimised via Newton-Raphson (warm-started at the MLE). Percentile method used for the 95% CI.

---

## Repository Structure

```
gompertz-mle-newton-raphson/
├── MTH210.R       # Main R script (score, Hessian, NR, bootstrap)
├── fort.68        # Input dataset
└── README.md
```

---

## Usage

```r
# Clone the repo and set working directory, then:
source("MTH210.R")
```

Output includes:
- MLE estimates `α̂` and `λ̂`
- Newton-Raphson iteration table
- Standard errors
- Wald 95% confidence intervals
- Bootstrap 95% confidence intervals

---

## Requirements

- R (≥ 4.0)
- No external packages required — base R only

---

## Statistical Inference / Computational Statistics
