"""Four cytosolic G34 substrates compete for one pool of human TGT.

Amounts are µM equivalents in the reference cytosol, time is h. The
laboratory reports extracellular doses in nM. The fitting projection
eliminates stationary protein stocks analytically. The cellular projection
calls the same flux law with the instantaneous free stocks and catalyst.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import solve_ivp

SPECIES = ("His", "Asn", "Asp", "Tyr")
# Burtnyak et al., doi:10.1073/pnas.2425364122 Fig 4B,C. Total q uptake
# with both transport routes in QTRT1-KO HeLa, and the residual after
# blockade. 0.032 pmol/min is INCLUDED in the 0.13 pmol/min total.
K_TRANSPORT_NM = 67.3
K_RESIDUAL_NM = 259.
RESIDUAL_FRACTION = .032 / .13
K_NUCLEOSIDE_NM = 174.  # Fig 4A, Q + QMP accumulation, QNG1-KO HeLa
# Purified human enzyme acting on human Tyr tRNA. Chen et al.,
# doi:10.1093/nar/gkq1188, Table 1. Transfer to other substrates is a
# hypothesis, represented by relative occupancy weights. Tyr weight = 1.
K_Q_UM = .26
K_TRNA_UM = .34
KCAT_H = .0082 * 3600
# Zhao et al. doi:10.1016/j.cell.2023.10.026, QTMAN/GTDC1 and QTGAL/B3GNTL1.
# Human enzyme half-saturation in µM. Values for Q-bearing acceptors
# and sugar donors, in Asp, Tyr order, match Q4AE62 and Q67FW5.
K_ACCEPTOR = (.078, .073)
K_DONOR = (69., 14.)
# Provisional *buffered* donor concentrations in µM, within the ranges
# summarized at https://www.glycoforum.gr.jp/article/27A21.html .
# No paired HeLa donor measurements. Use these only to translate an
# apparent Vmax into an illustrative enzyme turnover, never fitted twice.
DONORS_UM = (5., 30.)  # GDP-Man and UDP-Gal respectively


def transport_q(dose_nm, max_u_h, carrier=1., residual=1.):
    """Decompose the combined q curve without adding a third route.

    Scale the positive difference by surface SLC35F2 relative to reference.
    The residual route has no assigned molecular identity. A zero residual
    stock would wrongly assert its absence. Use capacity multipliers instead.
    """
    total = max_u_h * dose_nm / (K_TRANSPORT_NM + dose_nm)
    other = max_u_h * RESIDUAL_FRACTION * dose_nm / (K_RESIDUAL_NM + dose_nm)
    return carrier * (total - other) + residual * other


def exchange(q, g, enzyme, kcat, weights, kq=K_Q_UM, kr=K_TRNA_UM, law="product"):
    """Four fluxes with shared occupancy; suitable for numbers or SC03 expressions.

    Product assumes independent saturations. Ping-pong omits the Kq*Kr
    term, a borrowed kinetic alternative (PMID 12877882). The RNA-bound
    human heterodimer is supported by PMID 34241577. No measured human
    four-substrate binding constants are implied. The 1e-15 guard only
    defines zero flux at the double-empty corner of the latter law.
    """
    h, a, d, y = (n * w for n, w in zip(g, weights, strict=True))
    load = h + a + d + y
    if law == "product":
        denominator = (kq + q) * (kr + load)
    elif law == "pingpong":
        denominator = (kq + q) * load + q * kr + 1e-15 * kq * kr
    else:
        raise ValueError(law)
    access = enzyme * kcat * q / denominator
    return access*h, access*a, access*d, access*y


def glycosylation(acceptor, donor, active, kcat, kr, ks):
    """One Q-tRNA and one donor per transfer. No loss of the base or enzyme."""
    return kcat * active * acceptor / (kr + acceptor) * donor / (ks + donor)


@dataclass(frozen=True)
class Pulse:
    pools: tuple[float, ...]
    uptake_u_h: float
    kcat_h: float
    weights: tuple[float, ...]
    active_tgt: float
    growth: float
    trna_loss: float = 0.
    export: float = 0.
    law: str = "product"
    ramp_h: float = 0.
    kq: float = K_Q_UM
    kr: float = K_TRNA_UM
    accessible: tuple[float, ...] = (1., 1., 1., 1.)
    mixing_h: float = 0.  # total fast↔slow exchange rate in h^-1
    acid_recovery: tuple[float, float] = (1., 1.)  # assay-only alternative

    def __post_init__(self):
        if len(self.weights) != 4 or len(self.pools) != 4:
            raise ValueError(f"Expected {SPECIES}")
        if len(self.accessible) != 4 or not all(0 < x <= 1 for x in self.accessible):
            raise ValueError("Only part of a carrier pool can be exchangeable")
        if len(self.acid_recovery) != 2 or not all(0 < x <= 1 for x in self.acid_recovery):
            raise ValueError("Acid-gel recovery must be in (0,1]")
        if self.law not in ("product", "pingpong"):
            raise ValueError(self.law)
        if min(self.pools) <= 0 or min(self.kq, self.kr) <= 0:
            raise ValueError("Pool amounts and Michaelis scales must be positive")
        if any(not math.isfinite(v) or v < 0. for v in (
            *self.weights, *self.pools, self.uptake_u_h, self.kcat_h, self.active_tgt,
            self.growth, self.trna_loss, self.export, self.ramp_h, self.kq, self.kr, self.mixing_h
        )):
            raise ValueError("Require finite nonnegative amounts and rates")

    @property
    def observation_gain(self):
        return np.asarray((1., 1., *self.acid_recovery))

    @property
    def renewal(self):
        return self.growth + self.trna_loss

    @property
    def capacity_u_h(self):
        return self.kcat_h * self.active_tgt


def solve_pulse(model, dose_nm, starts, hours, *, carrier=1., residual=1., rtol=2e-7,
                method="LSODA", dense=False):
    """Short, buffered free-base exposure. No QNG1 flux or external Q.

    The fast projection uses one active steady-state heterodimer amount.
    In each conserved pool, G = pool − all modified forms. Growth and
    degradation replace tRNAs as G. Hydrolysis of lost tRNAs is omitted
    here. Denote the lumped free q exit rate by export. A finite ramp
    models first-order transit between uptake and cytosolic appearance.
    """
    if dose_nm < 0 or min(carrier, residual) < 0:
        raise ValueError("Negative input")
    hours = np.asarray(hours, dtype=float)
    if hours.ndim != 1 or not len(hours) or hours[0] < 0 or np.any(np.diff(hours) <= 0):
        raise ValueError("Use a strictly increasing time grid")
    f0 = np.asarray(starts, dtype=float)
    if f0.shape != (4,) or np.any(f0 < 0) or np.any(f0 > 1):
        raise ValueError("Four initial fractions required")
    import_rate = transport_q(dose_nm, model.uptake_u_h, carrier, residual)
    # With no mixing a protected pool remains unmodified during this exposure.
    # Measured fractions always have the complete pool in their denominator.
    pools = tuple(p*a for p, a in zip(model.pools, model.accessible))
    f0 = f0 / model.observation_gain
    protected = tuple(p*(1.-a) for p, a in zip(model.pools, model.accessible))
    mixing = model.mixing_h
    if mixing and any(protected[:2]):
        raise ValueError("Reversible protection is represented for Asp and Tyr only")
    if np.any(f0 > model.accessible):
        raise ValueError("Initial modification exceeds the accessible fraction")
    growth, renew, export = model.growth, model.renewal, model.export
    kcat, enzyme, weights = model.kcat_h, model.active_tgt, model.weights
    kq, kr, law, tau = model.kq, model.kr, model.law, model.ramp_h

    def rhs(t, state):
        q, mh, ma, md, my = state[:5]
        nd, ny = state[5:] if mixing else protected[2:]
        g = (pools[0]-mh, pools[1]-ma, model.pools[2]-nd-md, model.pools[3]-ny-my)
        vh, va, vd, vy = exchange(q, g, enzyme, kcat, weights, kq, kr, law)
        entry = import_rate if tau == 0 else import_rate * (-math.expm1(-t/tau))
        change = (entry - (growth+export)*q - vh - va - vd - vy, vh - renew*mh,
                  va - renew*ma, vd - renew*md, vy - renew*my)
        if not mixing:
            return change
        # G exchanges reversibly between exposed and protected forms.
        # At depletion, the specified fraction is exposed. New G carriers
        # enter at the same partition. No modified tRNA hides in this law.
        nd_rate = renew*(protected[2]-nd) + mixing*((1-model.accessible[2])*(g[2]+nd)-nd)
        ny_rate = renew*(protected[3]-ny) + mixing*((1-model.accessible[3])*(g[3]+ny)-ny)
        return (*change, nd_rate, ny_rate)

    initial = np.r_[0., f0 * model.pools]
    if mixing:
        initial = np.r_[initial, protected[2:]]
    solution = solve_ivp(rhs, (0., hours[-1]), initial, t_eval=hours, dense_output=dense,
                         method=method, rtol=rtol, atol=rtol*1e-3)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution


def solve_glyco(model, total, starts, capacity, hours, *, rtol=2e-7, method="LSODA",
                law="saturating", acceptor_k=K_ACCEPTOR):
    """Glycosylation is downstream of exchange in the buffered-donor projection.

    Integrate *glycosylated* Asp and Tyr conditional on the interpolated
    total-modified amounts from solve_pulse(..., dense=True). Non-glycosylated
    Q is their difference. capacity includes donor saturation at fixed donor.
    """
    if total.sol is None or min(capacity) < 0:
        raise ValueError("Need a dense trajectory and nonnegative capacities")
    initial = total.y[3:5, 0] - np.array(starts) * model.pools[2:]
    if np.any(initial < -1e-10):
        raise ValueError("Initial Q intermediate cannot exceed total modified")
    renew = model.renewal
    if law not in ("saturating", "linear"):
        raise ValueError(law)

    def rhs(t, state):
        d, y = total.sol(t)[3:5] - state
        if law == "linear":
            return (capacity[0]*d - renew*state[0], capacity[1]*y - renew*state[1])
        return (capacity[0] * d / (acceptor_k[0] + d) - renew * state[0],
                capacity[1] * y / (acceptor_k[1] + y) - renew * state[1])

    sol = solve_ivp(rhs, (0., hours[-1]), np.maximum(initial, 0.), t_eval=hours,
                    method=method, rtol=rtol, atol=rtol*1.e-3)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol
