"""Compare cytosolic C18:1 trapping by ACSL1 with FABP1 delivery to
FATP4. At fixed lipolysis follow residual free acid seen by UCP4,
CPT1 access and AMP formation. Each ligation conserves one C18:1
chain and one CoA across the free and ester pools.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_lipe import oleate
from runs.contributions.l03_linoleate_cpt import LongAcidActivation
from runs.contributions.l05_pnpla2 import ligase, atp_c, amp, ppi
from runs.contributions.l06_scd5 import coa, oleoyl
from runs.contributions.l09_turnover import Access


class OleateActivation(LongAcidActivation):
    source = (
        "Human-GEM 2.2 MAR00263, select existing ACSL1 on the "
        "cytosolic face from alternative ligases. Borrow ACSL1 "
        "linoleate rate 1/(U^3 T) under dilute combined fatty acid "
        "occupancy and buffered Mg. No selective channeling into CPT1."
    )


parts: tuple[Component, ...] = (
    OleateActivation(enzyme=ligase, acid=oleate, free=coa, acyl=oleoyl, atp=atp_c, amp=amp, ppi=ppi),
    Access(pool=oleate).named("cytosolic_oleate_access"),
)
start: dict[Stock, Quantity] = {}
