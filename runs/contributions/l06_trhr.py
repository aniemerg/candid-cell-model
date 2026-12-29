"""P34981. In a producer pulse count l02_qpct mature sites
through SNARE-dependent release with receptor absent. In a
pituitary responder supply extracellular TRH without proTRH
delivery and compare PLC input at matched Gq as TRHR varies.
No required autocrine loop. Include ligand in bound and coupled
totals, resting Gq in coupled and free GDP after exchange.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l02_qpct import product
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_mln import MotilinRelease, ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThyroliberinRelease(MotilinRelease):
    source = (
        "PMID 16204236 proTRH regulated sorting. Assume amidation "
        "complete as in l02_trh. Borrow motilin effective packaging "
        "1/(U T) and fusion 2/(U T) under sustained secretory drive, "
        "one SNARE set per cargo unit, immediate slot reuse."
    )


class ThyroliberinBinding(NeurokininBCapture):
    source = (
        "doi:10.1038/s41421-022-00477-0 TRH receptor structural "
        "activation study. Assume mature ligand then Gq docking on "
        "a closed receptor pulse. Borrow TACR3 1/(U T) association, "
        "1/T escape and exchange 1/T at unit nucleotide."
    )


slots, packaged, outside, surface, bound, coupled = states = tuple(cell.stock(cytosol, name, U) for name in (
    "trh_priming_capacity", "export_ready_trh", "outside_trh",
    "surface_trhr", "trh_trhr", "trh_trhr_gnaq_gdp",
))
parts: tuple[Component, ...] = (
    ThyroliberinRelease(cargo=product, slots=slots, packaged=packaged, released=outside,
                        ready=ready, cis=cis),
    ThyroliberinBinding(ligand=outside, receptor=surface, bound=bound, ternary=coupled,
                        inactive=resting, engaged=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
