"""Q9UK05. A source for the BMP9 dimer that l02_eng presents to ENG
and ALK1. At matched Golgi proBMP9 vary active FURIN and compare the
mature ligand reaching ENG and ALK1 with the unprocessed dimer that
leaves uncut and cannot signal. FURIN is recruited to the precursor
and released intact after cleavage. Each precursor dimer becomes one
mature dimer or one unprocessed dimer. The two prodomains stay on the
mature dimer without blocking it, so they are not counted as a free
product and the ligand stock keeps its dimer units. Hepatocyte
producer context. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_eng import ligand
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class ProBmpNineProcessing(Component):
    source = (
        "PMID 21710321 (Bidart 2012, human plasma and liver cells) "
        "BMP9 is made by hepatocytes and circulates about 60 percent "
        "as mature dimer with its prodomain attached and active, and "
        "about 40 percent unprocessed and inactive until cut by "
        "furin. Figures as recalled from that abstract. Brown 2005 "
        "J Biol Chem 280:25111, the pro-region stays associated and "
        "does not inhibit. Borrowed from the Golgi FURIN modules "
        "(l06_mmp11, l11_gas6): 1/(U T) encounter and one FURIN held "
        "per precursor. Assumed: both chains are cut within one 2 T "
        "visit. Measured ratio used once: the 0.33/T uncut exit is "
        "set so that the reference 0.5 U FURIN gives roughly 60:40 "
        "cut to uncut. That reading assumes equal clearance of both "
        "forms and no cutting after secretion, and is replaceable."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    uncut: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(0.5 / T, nonnegative=True)
    bypass = parameter(0.33 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * precursor,
                 per_cycle=[move(1, precursor, held), spend(1, enzyme)])
    cut = cycle(rate=cleavage * held,
                per_cycle=[move(1, held, mature), form(1, enzyme)], publish_extent=True)
    leak = flow(source=precursor, target=uncut, rate=bypass * precursor, publish_total=True)


class Bmp9Secretion(SurfaceDelivery):
    source = (
        "PMID 21710321 secreted, circulating ligand. Borrow the common "
        "2 T Golgi dispatch time. The existing l02_eng stock is the "
        "extracellular dimer, here arriving with prodomains attached. "
        "Their displacement at type II receptor binding is not tracked."
    )


# Owned here: the Golgi precursor, its FURIN-held form, the Golgi mature
# dimer and the unprocessed secreted dimer. FURIN and the extracellular
# ligand keep their owners and policies (ligand_access in l02_eng).
precursor, held, mature, uncut = states = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_pro_bmp9_dimer", "golgi_furin_pro_bmp9_dimer", "golgi_mature_bmp9_dimer",
    "external_unprocessed_pro_bmp9_dimer",
))
parts: tuple[Component, ...] = (
    ProBmpNineProcessing(enzyme=furin, precursor=precursor, held=held, mature=mature,
                         uncut=uncut).named("l06_gdf2_furin_processing"),
    Bmp9Secretion(arrived=mature, exposed=ligand).named("l06_gdf2_secretion"),
    Access(pool=precursor).named("l06_gdf2_golgi_precursor_access"),
    synthesis(precursor, 0 * U / T, source="Optional hepatocyte proBMP9 delivery. No Translation makes GDF2 yet."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
