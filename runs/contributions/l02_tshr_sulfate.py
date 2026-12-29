"""P16473, Golgi Tyr385 reporter. PMID 11847099 found sulfation
important for TSH recognition. doi:10.1038/s41586-022-05173-3
Extended Data 1g found comparable signaling without it. Allow both
forms to signal. Use equal kinetics by default and compare higher
marked TSH association as the earlier study's directional scenario.
Do not infer effects on thyrostimulin or SCRIB recognition.

Use Golgi input instead of preloaded surface receptor. Treat the
existing cohort as unmarked in this comparison. Track Gs exchange
at matched TSH and vary Golgi PAPS. One PAP per added sulfate.
Marked Golgi, surface, SCRIB, internal and both ligand-bound forms
each retain one sulfate and receptor. Ignore other sulfation sites.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_gal3st1 as sulf, l02_gphb5 as signal, l06_tshr as traffic
from runs.contributions.l02_tshb import outside
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorSulfation(sulf.Sulfation):
    source = "Assume luminal TPST2 access at the generic peptide rate. Isoform selectivity unresolved."


precursor = golgi_stock("unmarked_tshr")
marked = golgi_stock("tshr_y385_sulfate")
surface, retained, internal, tsh, other = states = tuple(
    cell.stock(cytosol, "tshr_y385_sulfate_" + name, U) for name in (
        "surface", "scrib", "internal", "tsh", "thyrostimulin",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("tshr_golgi_access"),
    ReceptorSulfation(active=sulf.tpst2, donor=sulf.paps, spent=sulf.pap,
                      acceptor=precursor, product=marked),
    SurfaceDelivery(arrived=precursor, exposed=traffic.surface).named("tshr_unmarked_delivery"),
    SurfaceDelivery(arrived=marked, exposed=surface).named("tshr_sulfate_delivery"),
    Access(pool=surface).named("tshr_sulfate_access"),
    Access(pool=outside).named("tsh_sulfation_choice"),
    traffic.ThyrotropinTraffic(receptor=surface, scaffold=traffic.lateral, retained=retained,
                               internal=internal, signal=traffic.active).named("sulfated_tshr_traffic"),
    *(signal.TSHRSignal(peptide=ligand, receptor=surface, bound=bound, trimer=signal.gs.trimer,
                        active=signal.gs.active, partner=signal.partner, gtp=signal.gtp,
                        gdp=signal.gdp).named(label)
      for ligand, bound, label in ((outside, tsh, "sulfated_tshr_tsh"),
                                   (signal.paired, other, "sulfated_tshr_thyrostimulin"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, precursor, marked)}
