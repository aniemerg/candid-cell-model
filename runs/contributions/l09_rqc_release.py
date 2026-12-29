"""R-HSA-9954727. PMIDs 33909987, 37120596 and 37676773
support recognition after alanine tailing. Reactome leaves the
release chemistry unresolved. Follow only a supplied releasable
fraction of l09_nemf, without assigning a nuclease or assuming an
immediately rechargeable tRNA. RCHY1 and KLHDC10 use the common
free client and charged UBE2D. Compare LTN1 recruitment at matched
completed-tail input with this route enabled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_nemf import waiting, pair, available
from runs.contributions.l09_klhdc10 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailedClientRelease(Component):
    source = (
        "Conditional boundary flux only. Recombine one NEMF and "
        "its LTN1:TCF25 reservation into a free RQC slot. Match "
        "3/(U T) LTN1 capture as a comparison scale, with zero "
        "eligibility by default. Assume immediate ribosome reuse "
        "as for l06_rqc. Account one unassigned tRNA equivalent."
    )
    completed: Stock = reads_amount(U)
    reservation: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    eligible = parameter(0, within=(0, 1))
    handoff = parameter(3 / (U * T), nonnegative=True)
    release = cycle(rate=eligible * handoff * completed * reservation,
                    per_cycle=[spend(1, completed), spend(1, reservation), form(1, slot),
                               form(1, ribosome), form(1, trna), form(1, peptide)],
                    publish_extent=True)


unresolved = cell.stock(cytosol, "rqc_released_ala_trna_equivalents", U)
parts: tuple[Component, ...] = (
    TailedClientRelease(completed=waiting, reservation=pair, slot=available,
                        ribosome=free, trna=unresolved, peptide=client),
    Access(pool=waiting).named("completed_nemf_access"),
    Access(pool=pair).named("reserved_ltn1_tcf25_access"),
)
start: dict[Stock, Quantity] = {unresolved: 0 * U}
