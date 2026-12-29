"""CORUM-2904. NDUFS4 seals the N module and lets NDUFAF2 go.

CORUM-2904 (PMID 12941961, Antonicka 2003, patient muscle, abstract
read) is one of seven complex I subcomplexes seen when assembly fails
and lists NDUFS4 with Q-module subunits. Its other members already
have owners in the l03_nduf and l02 modules. NDUFS4 did not.

PMID 32335026 (Adjobo-Hermans 2020, abstract read; Ndufs4 knockout
mice, their fibroblasts, and NDUFS4-mutated patient cells): without
NDUFS4, NDUFA12 is almost absent, other complex I subunits halve and
NDUFAF2 rises most among assembly factors. NDUFAF2 stays attached to
an inactive 830 kDa subcomplex, while some active enzyme remains.

l02_ndufaf2 let NDUFAF2 leave as soon as NDUFV1 joined. Now that join
gives a set that has its N module but still carries NDUFAF2. NDUFS4
must bind to complete the set and release the factor. Until then the
N module can fall off again, returning loaded NDUFV1. NDUFA12 and
NDUFS6 are absorbed in the NDUFS4 step. The unaided route of
l03_ndufv1 is kept and takes no NDUFS4, standing in for the residual
active enzyme, so it hides part of the demand for NDUFS4.

Another component sees low NDUFS4 trap NDUFAF2 on unfinished sets.
Free NDUFAF2 falls, more N-module-free sets decay unprotected, and
fewer complete sets reach the Q-module and ND1 join and l10_complex_i.
One NDUFS4 leaves with each finished set. Implemented, not executed.

Primary human hepatocytes: 4.31e5 NDUFS4 copies per cell (Niu et al.,
PMID 35579278, row 2278), about 2.4 times NDUFAF2 in the same table.
Totals are mostly assembled protein and are not mapped to U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ndufaf2 import free as factor, held, joined
from runs.contributions.l03_ndufs2 import rest
from runs.contributions.l03_ndufv1 import loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NModuleSealing(Component):
    source = (
        "PMID 32335026 gives the dependence, no rate. Assumed: one "
        "NDUFS4 per set at the 1/(U T) used for other complex I joins, "
        "and a 0.2/T loss of an unsealed N module, a 5 T stay."
    )
    seal: Stock = reads_amount(U)
    unsealed: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    falling = parameter(0.2 / T, nonnegative=True)
    finish = cycle(rate=binding * seal * unsealed,
                   per_cycle=[spend(1, seal), move(1, unsealed, complete), form(1, chaperone)],
                   publish_extent=True)
    fall = cycle(rate=falling * unsealed,
                 per_cycle=[move(1, unsealed, held), form(1, loaded)], publish_extent=True)


ndufs4 = cell.stock(matrix, "free_ndufs4", U)
# Measured: non-dividing primary human hepatocyte NDUFS4 half-lives 103.044
# and 83.932 h (Mathieson et al., PMID 29449567, row 2968, gene-level).
# Mean on a 10 min per T clock. Mostly assembled protein, so a proxy for
# the free chain, whose own loss is probably faster.
loss = 0.693147 / (93.488 * 6 * T)
parts: tuple[Component, ...] = (
    NModuleSealing(seal=ndufs4, unsealed=joined, complete=rest, chaperone=factor,
                   held=held, loaded=loaded).named("l03_ndufs4_n_module_sealing"),
    Access(pool=ndufs4).named("l03_free_ndufs4_access"),
    synthesis(ndufs4, loss * (1 * U), source="Effective import balancing 1 U free chain. Assembly demand draws it down."),
    degradation(ndufs4, loss, source="Measured hepatocyte half-life, PMID 29449567 row 2968."),
)
# Illustrative: supply waiting sets and loaded NDUFV1, lower NDUFS4 and
# compare unsealed sets, free NDUFAF2 and complete sets.
start: dict[Stock, Quantity] = {ndufs4: 1 * U}
