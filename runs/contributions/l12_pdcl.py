"""Q13371. PMID 12466282 identifies an N-terminal CK2 target
cluster in long PhLP. PMC1142607 links cluster phosphorylation to
G beta-gamma assembly. Assume three transfers for a fully primed
cohort without assigning order or requiring full occupancy in vivo.
Exclude short isoforms. Existing l02_gnb5.pdcl and its effective
supply are already competent as in l02_gnb1.

Replace a fraction of preloaded helper with unprimed long PDCL.
At equal GNB1 and GNG2 compare G beta-gamma delivery and CCT
availability for ACTB folding. Include partial forms in PDCL totals
and count one ADP per new phosphate. Primed helper carries three
through client binding, release and retirement from the model.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_gnb5 import pdcl
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhlpTransfer(CadherinTailTransfer):
    source = (
        "Borrow cytosolic CK2 transfer law from pro-CDH1, one event "
        "per T per substrate at 1 U enzyme and saturating ATP, 1 U "
        "ATP midpoint. Assume stable intermediates for this pulse."
    )


bare, mono, double = (cell.stock(cytosol, f"long_pdcl_{n}p", U) for n in range(3))
parts: tuple[Component, ...] = tuple(
    PhlpTransfer(kinase=active, before=a, after=b, atp=atp_c, adp=adp_c).named(f"prime_pdcl_{n}")
    for n, (a, b) in enumerate(((bare, mono), (mono, double), (double, pdcl)), 1)
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, mono, double)}
