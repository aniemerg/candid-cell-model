"""Q8N183 NDUFAF2 (B17.2L). Which assembly waits on this chaperone?

PMID 16200211 (patient fibroblasts and control cells): B17.2L is
absent from the mature enzyme and associates with a large, about
830 kDa, complex I subassembly. Without it less holoenzyme forms,
and re-expression restores assembly. Later work places it on the
intermediate that still lacks the NADH-oxidizing N module (PMIDs
19384974, 27626371). Residual assembly without the factor means an
unaided route exists.

Client: the complementary set that still lacks loaded NDUFV1 in
l03_ndufv1, this cell's stand-in for the N-module-free intermediate.
One NDUFAF2 holds one such set. The held set accepts loaded NDUFV1
at the unaided rate. The factor stays on that set until NDUFS4 seals
the N module in l03_ndufs4, which completes it and frees NDUFAF2.
Unheld sets now decay slowly. That loss is new here and is what
gives protection an effect. With NDUFAF2 short, sets are lost while
they wait for NDUFV1, and fewer reach Q-module and ND1 joining.

Hepatocytes hold 1.77e5 total copies per cell (PMID 35579278,
estimated median of 3), about 1.6 times TIMMDC1 in the same table.
Totals include bound factor and are not converted to U. Start 1 U.
Count the sets across waiting, held, completed and lost forms, and
NDUFAF2 across free, holding and unsealed forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ndufv1 import loaded, partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NModuleWait(Component):
    source = (
        "Assumed rates. Unit capture and a 10 T unproductive "
        "residence for a stabilizing factor. Joining uses the "
        "1/(U T) of the unaided l03_ndufv1 step, so the factor "
        "protects without speeding the join. NDUFA12, which takes "
        "the factor's place in the enzyme, is absorbed in the NDUFS4 "
        "step of l03_ndufs4."
    )
    chaperone: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * chaperone * waiting,
                 per_cycle=[move(1, waiting, held), spend(1, chaperone)])
    drop = cycle(rate=off * held,
                 per_cycle=[move(1, held, waiting), form(1, chaperone)])
    join = cycle(rate=joining * held * loaded,
                 per_cycle=[move(1, held, joined), spend(1, loaded)],
                 publish_extent=True)


free, held, joined = states = tuple(cell.stock(matrix, name, U) for name in (
    "free_ndufaf2", "ndufaf2_sets_before_ndufv1", "ndufaf2_sets_with_unsealed_n_module",
))
# Mathieson PMID 29449567 Data 2 row 2950, non-dividing primary human
# hepatocytes, total NDUFAF2 119.122 and 119.029 h. Gene-level match.
# Apply the mean to free factor only on the 10 min/T sensitivity mapping
# l02_dnajc3 borrows. A proxy, not a measured free-pool lifetime.
loss = 0.693147 / (119.0755 * 6)
parts: tuple[Component, ...] = (
    Access(pool=free).named("l02_ndufaf2_access"),
    Access(pool=held).named("l02_ndufaf2_held_set_access"),
    NModuleWait(chaperone=free, waiting=partners, held=held, loaded=loaded,
                joined=joined).named("l02_ndufaf2_n_module_wait"),
    synthesis(free, loss * U / T, source="Assume balanced matrix-side delivery at 1 U free."),
    degradation(free, loss / T, source="Hepatocyte proxy as above."),
    # Assumed. A 20 T lifetime for an unprotected intermediate, the scale
    # used for unassembled mitochondrial machinery. Held sets are exempt.
    degradation(partners, 0.05 / T, source="Assumed loss of unprotected N-module-free sets."),
)
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U, joined: 0 * U}
