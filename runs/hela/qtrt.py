"""Cytosolic delivery and chain accounting for the 1:1 HeLa TGT complex.

Amounts are in HeLa U per reference cell (1 U = 0.94 amol at the default
volume), fluxes in U/h and first-order rates in h⁻¹. Completed chains enter
the expression program's protein totals. Folding changes their availability
within those totals.
"""

from dataclasses import dataclass
import math


# Boundless f714613a2f4d08c0774b0870f6f908d2ee0d08c2:
# runs/contributions/l06_queuine.py:112–131 requests one QTRT1 (Q9BXR0)
# folding step and direct QTRT2 (Q9H974) delivery. In runs/expression_sources.py,
# Delivery.speed is 1/T and replace_supply defaults to the original supply
# for both genes. runs/elongation_parameters.py:13 assumes 10 minutes per T.
# Transfer 1/T as 6/h, an assumed rate with an implicit folding mechanism
# and a mean folding-only wait of 10 minutes before accounting for loss.
BOUNDLESS_FOLDING_H = 6.0


@dataclass(frozen=True)
class DeliveryFlux:
    immature_u_h: float  # signed derivative of the immature subset
    ready_u_h: float  # newly competent chains, before accessibility


@dataclass(frozen=True)
class QtrtDelivery:
    """Use immediate release by default, or a first-order QTRT1 folding step."""

    folding_h: float | None = None
    start: str = "balanced"

    def __post_init__(self):
        if self.folding_h is not None and (
            not math.isfinite(self.folding_h) or self.folding_h <= 0.0
        ):
            raise ValueError("QTRT1 folding requires a finite positive rate in h^-1")
        if self.start not in ("balanced", "empty"):
            raise ValueError("QTRT1 delivery start must be 'balanced' or 'empty'")

    def initial_immature_u(self, completion_u_h: float, chain_loss_h: float) -> float:
        """Stationary subset at the caller's pre-dose completion and exit rates.

        An empty start treats all initial QTRT1 as mature and delays only
        subsequent completions.
        """
        if self.folding_h is None or self.start == "empty":
            return 0.0
        return completion_u_h / (self.folding_h + chain_loss_h)

    def flux(self, immature_u: float, completion_u_h: float, chain_loss_h: float) -> DeliveryFlux:
        """Partition actual QTRT1 completions from expression.Program.flux.

        Program.flux returns complete_h in chains per cell per hour. Convert
        it to U/h with Context.copies_per_u before passing it here.
        Reuse the total protein's intrinsic loss and growth dilution in
        the immature subset. This assigns the same lifetime before and
        after maturation, an assumption in the HeLa port. The expression
        program accounts for the full chain input and loss.
        """
        if self.folding_h is None:
            return DeliveryFlux(0.0, completion_u_h)
        # Keep the signed state visible if BDF undershoots an empty pool.
        # No negative folding flux or reverse delivery is assigned to it.
        ready = self.folding_h * max(0.0, immature_u)
        return DeliveryFlux(completion_u_h - ready - chain_loss_h * immature_u, ready)


@dataclass(frozen=True)
class ChainPartition:
    """One QTRT chain inventory, including one chain per bound complex."""

    total_u: float
    immature_u: float
    accessible_fraction: float
    bound_u: float

    @property
    def mature_u(self) -> float:
        return self.total_u - self.immature_u

    @property
    def accessible_u(self) -> float:
        return self.mature_u * self.accessible_fraction

    @property
    def inaccessible_u(self) -> float:
        return self.mature_u - self.accessible_u

    @property
    def raw_free_u(self) -> float:
        """Signed balance for output, including any deficit in accessible chains."""
        return self.accessible_u - self.bound_u

    @property
    def free_u(self) -> float:
        """Nonnegative substrate amount for the assembly law."""
        return max(0.0, self.raw_free_u)


def partition(
    total_qtrt1_u: float,
    total_qtrt2_u: float,
    immature_qtrt1_u: float,
    tgt_u: float,
    accessible_fraction: float,
) -> tuple[ChainPartition, ChainPartition]:
    """Apply the accessible fraction to mature chains and keep raw balances."""
    return (
        ChainPartition(total_qtrt1_u, immature_qtrt1_u, accessible_fraction, tgt_u),
        ChainPartition(total_qtrt2_u, 0.0, accessible_fraction, tgt_u),
    )


def initial_tgt_u(
    total_qtrt1_u: float,
    total_qtrt2_u: float,
    immature_qtrt1_u: float,
    accessible_fraction: float,
    pairing_per_u_h: float,
    tgt_loss_h: float,
) -> float:
    """Solve the existing balance b(A1−E)(A2−E) = loss*E for E in U.

    Preserve Context.tgt at HeLa 252b86682e7f22357d6802e9add9b2e8388135f8.
    A1 and A2 are accessible mature amounts in U. The caller supplies b
    in (U h)⁻¹ and the faster intrinsic chain loss plus dilution in h⁻¹.
    """
    first, second = partition(
        total_qtrt1_u, total_qtrt2_u, immature_qtrt1_u, 0.0, accessible_fraction
    )
    if min(first.mature_u, second.mature_u) < 0.0:
        raise ValueError("Starting QTRT immature amount exceeds its total")
    a1, a2 = first.accessible_u, second.accessible_u
    if not pairing_per_u_h or not a1 or not a2:
        return 0.0
    loss_over_pairing = tgt_loss_h / pairing_per_u_h
    total = a1 + a2
    discriminant = (a1 - a2) ** 2 + loss_over_pairing * (2 * total + loss_over_pairing)
    return 2 * a1 * a2 / (total + loss_over_pairing + math.sqrt(discriminant))
