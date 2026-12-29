"""Compare SYN1 reset and NOS1 output at fixed apo sets and
variable cytosolic PTPA. Include priming complex in PTPA and PP2A
totals. During hydrolysis count the trapped dimer in both NOS1 and
PP2A totals. One phosphate is released per effective CaMKI mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pak3_syn1 import pp2a
from runs.contributions.l02_ptpa import Pp2aActivation
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_camk1_nos1 import marked
from runs.contributions.l11_nos1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuronalActivation(Pp2aActivation):
    source = (
        "OmniPath Q15257-P29475 direction corrected. PMID 24100351 "
        "PTPA supports PP2A maturation. Use a separate cytosolic "
        "apo cohort, one reserved scaffold and regulatory partner "
        "per catalytic site, with rapid assembly after metal loading. "
        "Borrow nuclear PTPA ATP budget and encounter rates."
    )


class DimerRescue(Component):
    source = (
        "PMID 11376664 PP2A removes the inhibitory neuronal NOS "
        "mark. Transfer to human CaMKI-marked NOS1 conditionally "
        "where both neuronal pools coexist. Assume protected silent "
        "encounter complex, buffered water and 1 T unit encounter "
        "and processing as in PP2A maturation."
    )
    phosphatase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * phosphatase * marked,
                 per_cycle=[move(1, marked, trapped), spend(1, phosphatase)])
    release = cycle(rate=processing * trapped,
                    per_cycle=[move(1, trapped, free), form(1, phosphatase), form(1, pi)],
                    publish_extent=True)


ptpa, latent, priming, trapped = (
    cell.stock(cytosol, name, U) for name in (
        "neuronal_ptpa", "apo_presynaptic_pp2a_sets", "ptpa_presynaptic_pp2a_sets", "pp2a_camki_nos1",
    )
)
parts: tuple[Component, ...] = (
    NeuronalActivation(free=ptpa, latent=latent, occupied=priming, active=pp2a,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
    DimerRescue(phosphatase=pp2a, marked=marked, trapped=trapped, free=enzyme, pi=phosphate_c),
    Access(pool=marked).named("camki_nos1_reset_or_loss"),
    Access(pool=pp2a).named("presynaptic_pp2a_access"),
    synthesis(ptpa, 0 * U / T, source="Optional cytosolic PTPA pulse."),
    degradation(ptpa, 0.1 / T, source="Borrow nuclear PTPA 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ptpa, latent, priming, trapped)}
