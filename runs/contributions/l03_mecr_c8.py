"""Human-GEM MAR02148 RHEA:44953. Q9BV79 accepts (2E)-octenoyl-CoA
in vitro (PMID 12654921). Access to the MCAD product in cells remains
uncertain. Use the same conditional exposure as C6, independently
adjustable. Reuse the MECR dimer and its l06_mecr turnover. No release
of ACP or mixing with the octanoyl-ACP cohort.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_mecr_c6 import CoaEnoylReduction, mecr, nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_etf import octanoyl, octenoyl


class OctanoylReturn(CoaEnoylReduction):
    source = (
        "Assume dilute C8 CoA reduction with C6 ceiling and buffered "
        "protons. Prefer no access by default given uncertain partition."
    )


route = OctanoylReturn(enzyme=mecr, substrate=octenoyl, saturated=octanoyl, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=octenoyl).named("matrix_trans_c8_access"),
)
# At the same initial MCAD pulse compare fraction 0 and 0.1. Each
# returned C8 consumes one NADPH and competes with ECHS1 hydration.
# Reoxidation transfers two electrons to ETF without C6 release.
start: dict[Stock, Quantity] = {}
