"""R-HSA-9824995. Resolve S409 priming by nuclear p90RSK,
then S405, S401 and S397 by GSK3B on one tracked MITF-M chain
per dimer. PMC4321275 supports a stability effect and detects
S401/S405 together. Order and assignment of S397 follow Reactome.
Assume a fivefold higher loss hazard only at the endpoint and no
loss of enhancer competence per se. No phosphatase or coincident
K206 modification during this short pulse.

At fixed RSK compare FRAT1 export of GSK3B with PMEL RNA production.
Count all dimers, including enhancer-bound states. Each step uses one
ATP, leaving ADP and a protein phosphate. Degradation exports attached
phosphates with the retired dimers. Nuclear ATP exchange assumed rapid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l05_mitf as m
from runs.contributions.l02_frat1 import kinase
from runs.contributions.l05_mettl1_s27 import rsk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MitfKinase(Component):
    source = "Borrow unit-input 1/T transfer hazard from p90RSK-dependent METTL1 marking."
    enzyme: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * before * atp,
                 per_cycle=[move(1, before, after), move(1, atp, adp)], publish_extent=True)


sites = ("s409", "s405", "s401", "s397")
states = tuple(cell.stock(nucleus, "mitf_m_through_" + site, U) for site in sites)
bound = tuple(cell.stock(nucleus, "pmel_mitf_through_" + site, U) for site in sites)
parts: tuple[Component, ...] = tuple(
    rule for i, site in enumerate(sites) for rule in (
        MitfKinase(enzyme=kinase if i else rsk, before=states[i-1] if i else m.free,
                   after=states[i], atp=atp_c, adp=adp_c).named("mitf_mark_" + site),
        Access(pool=states[i]).named("mitf_access_" + site),
        m.PmelBinding(factor=states[i], vacant=m.vacant, bound=bound[i]).named("pmel_bind_" + site),
        m.PmelOutput(bound=bound[i], opened=m.ac.opened, closed=m.ac.closed, productive=m.ac.productive,
                     actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=m.rna).named("pmel_tx_" + site),
        degradation(states[i], (0.5 if i == 3 else 0.1) / T, source="Assumed free loss as described above."),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *bound)}
