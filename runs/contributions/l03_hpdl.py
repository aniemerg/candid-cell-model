"""Q96IR7 RHEA:21376. Connect tyrosine-derived rings to the C50 tail.

PMID 34471290 human-cell tracing places 4-hydroxymandelate on the
CoQ headgroup route. Assume rapid access of TAT product to HPDL.
Represent unresolved steps to 4-hydroxybenzoate as effective first-order
processing. Retain displaced C1 in a ledger without assigning chemical
identity, enzyme or redox stoichiometry to this interval. Each C9 input
then supplies one CO2, one C1 equivalent and one C7 ring precursor.
COQ2 spends one PDSS1/2 tail. COQ6 and COQ3 feed the shared COQ4 step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l05_tat import hpp
from runs.contributions.l06_pdss1 import tail
from runs.contributions.l10_coq4 import benzoate, late
from runs.contributions.l10_coq6 import active as coq6
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AromaticSupply(Component):
    source = (
        "Assume Fe-loaded HPDL and sustained processing capacity. "
        "At unit pools use a 1 T HPDL timescale like TAT and "
        "a slower 2 T effective processing delay. Share TAT product "
        "with reverse transamination up to 2/T."
    )
    hpdl: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    mandelate: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    convert = cycle(
        rate=activity * hpdl * substrate * oxygen,
        per_cycle=[spend(1, substrate), spend(1, oxygen), form(1, gas), form(1, mandelate)],
        publish_extent=True,
    )
    shorten = cycle(rate=processing * mandelate,
                    per_cycle=[spend(1, mandelate), form(1, ring), form(1, removed)])


class EarlyRingProcessing(Component):
    source = (
        "Human COQ2 Q96H96, COQ6 Q9Y2Z9 and COQ3 Q9NZJ6, PMID 38425362. "
        "Assume rapid electron relay as in l10_coq6 and reuse the "
        "COQ3 capacity within l10_coq4.late. Low occupancy on both "
        "reused enzymes. Assume 1 T per step at unit pools."
    )
    transferase: Stock = reads_amount(U)
    hydroxylase: Stock = reads_amount(U)
    methylase: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * U * T), nonnegative=True)
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    link = cycle(rate=transfer * transferase * ring * tail,
                 per_cycle=[spend(1, ring), spend(1, tail), form(1, linked), form(1, ppi)])
    hydroxylate = cycle(
        rate=oxidation * hydroxylase * linked * oxygen * nadph,
        per_cycle=[spend(1, linked), spend(1, oxygen), spend(1, nadph), form(1, nadp), form(1, diol)],
    )
    methylate = cycle(
        rate=methylation * methylase * diol * sam,
        per_cycle=[spend(1, diol), spend(1, sam), form(1, ready), form(1, sah)], publish_extent=True,
    )


hpdl, coq2, mandelate, ring, removed, linked, diol = (
    cell.stock(matrix, name, U) for name in (
        "active_hpdl", "active_coq2", "s_4_hydroxymandelate", "4_hydroxybenzoate",
        "hma_displaced_carbon", "decaprenyl_hydroxybenzoate", "decaprenyl_dihydroxybenzoate",
    )
)
supply = AromaticSupply(hpdl=hpdl, substrate=hpp, oxygen=oxygen, gas=co2,
                        mandelate=mandelate, ring=ring, removed=removed)
route = EarlyRingProcessing(transferase=coq2, hydroxylase=coq6, methylase=late, tail=tail, ring=ring,
                            ppi=ppi, linked=linked, diol=diol, oxygen=oxygen, nadph=nadph, nadp=nadp,
                            sam=sam, sah=sah, ready=benzoate)
parts: tuple[Component, ...] = (
    supply, route,
    *(part for e in (hpdl, coq2) for part in (
        synthesis(e, 0.1 * U / T, source="Assume unit competent protein delivery balance."),
        degradation(e, 0.1 / T, source="Borrow COQ6 mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {
    hpdl: 1 * U, coq2: 1 * U, mandelate: 0 * U, ring: 0 * U, removed: 0 * U,
    linked: 0 * U, diol: 0 * U,
}
