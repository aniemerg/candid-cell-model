"""Gate COPII access of the existing MPPE1-trimmed GPI cohort.

Compare PGAP3 delivery with equal PGAP5 activity and different p24
return via ARF1 and SEC22B. Follow free ER-ready anchor and coated
cargo separately. Each trimmed anchor has already released one
phosphoethanolamine in AnchorProcessing. No second MPPE1 flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_pigk import ready
from runs.contributions.l11_p24 import returned


class RemodelledAnchorAccess(Component):
    source = (
        "Q53F39 RHEA:83747 PMID 19837036 MPPE1/PGAP5 glycan processing "
        "and PMID 21727194 mammalian p24-dependent ER exit sorting. "
        "Assume the returned p24 dimer represents competent receptor "
        "capacity. Treat sorting as a transient encounter with rapid "
        "local receptor reuse. Assume 0.1/T residual access from "
        "unresolved resident receptors and 0.8/T per returned unit, "
        "matching COPII 0.9/T demand at unit p24 and free coat."
    )
    substrate: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    recognition = parameter(0.8 / (U * T), nonnegative=True)
    access = share(substrate, capacity=(basal + recognition * receptor) * substrate, grant=proportional)


parts: tuple[Component, ...] = (RemodelledAnchorAccess(substrate=ready, receptor=returned),)
start: dict[Stock, Quantity] = {}
