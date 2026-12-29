"""CORUM-6405. COX1 ribosomes wait for imported COX4 on COX14:COA3.

CORUM-6405 (PMID 23260140, Mick 2012, human cells, abstract read) is
COX1 with MITRAC12 (COA3) and SURF1. SURF1 already acts in l02_cox19
and COA3 in l02_coa3 and l02_cox14, all on finished COX1. The paper
also links assembly state to mitochondrial translation. PMID 27693358
(Richter-Dennerlein 2016, human mitochondria, abstract read) shows how:
ribosomes on COX1 mRNA engage the assembly factors in the inner
membrane, and when cytochrome c oxidase assembly fails translation
arrests with a partly inserted COX1 chain. That primed chain can be
retrieved for assembly. Translation thus adapts to the influx of
nuclear-encoded subunits.

Here a ribosome that starts MT-CO1 while inserted COX4I1 is scarce
arrests. It keeps one 28S, one 39S, the message and its peptide
material. A free COX14:COA3 pair docks on it reversibly. Inserted
COX4I1 then retrieves the chain straight into the COX4-paired MITRAC of
l02_cox14 and frees both subunits and the message. An undocked arrested
ribosome can also finish slowly and give free COX1.

Another component sees low COX4 import hold back the message, so
translate_mt_co1 in l03_trmt61b falls, less unpaired COX1 reaches
AFG3L2, and fewer free subunits remain for the other mitochondrial
messages. Renewed COX4 import gives a quick burst of paired COX1. The
arrested ribosome also occupies COX14:COA3 needed by finished chains.

Ribosomes, message and COX14:COA3 are conserved across arrest. One
ribosome per message. The m1A-marked message is not primed here. MT-CO1
message starts empty, so the default cell is unchanged. Hepatocyte
totals (Niu PMID 35579278: COA3 6.59e5, MT-CO1 6.5e4 copies per cell)
are not mapped to U. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox14 import free as pair, paired
from runs.contributions.l03_timm23_sort import inserted
from runs.contributions.l03_trmt61b import co1 as message, material, mature_large, protein, small
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class NascentCox1Arrest(Component):
    source = (
        "PMID 27693358 for the arrested state and its rescue, no rate "
        "taken. Assumed: priming at the 0.5/(U U U T) translation slope "
        "of l03_trmt61b, reduced by half at 1 U inserted COX4I1. "
        "Docking 1/(U T) and 0.5/T release as for early MITRAC in "
        "l02_coa3. Retrieval 1/(U T), the COX4 joining rate of "
        "l02_cox14. Unassisted completion 0.1/T, a slow leak. Peptide "
        "material is spent once, at priming. Energy is buffered."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    retrieval = parameter(1 / (U * T), nonnegative=True)
    leak = parameter(0.1 / T, nonnegative=True)
    prime = cycle(rate=activity * ssu * lsu * message * material * midpoint / (midpoint + imported),
                  per_cycle=[spend(1, ssu), spend(1, lsu), spend(1, message), spend(1, material),
                             form(1, primed)], publish_extent=True)
    dock = cycle(rate=docking * primed * factor,
                 per_cycle=[move(1, primed, docked), spend(1, factor)])
    undock = cycle(rate=undocking * docked,
                   per_cycle=[move(1, docked, primed), form(1, factor)])
    retrieve = cycle(rate=retrieval * docked * imported,
                     per_cycle=[move(1, docked, paired), spend(1, imported), form(1, ssu),
                                form(1, lsu), form(1, message)], publish_extent=True)
    finish = cycle(rate=leak * primed,
                   per_cycle=[move(1, primed, product), form(1, ssu), form(1, lsu),
                              form(1, message)], publish_extent=True)


primed = cell.stock(matrix, "arrested_mitoribosome_nascent_cox1", U)
docked = cell.stock(matrix, "arrested_mitoribosome_cox1_cox14_coa3", U)
parts: tuple[Component, ...] = (
    NascentCox1Arrest(ssu=small, lsu=mature_large, message=message, material=material,
                      primed=primed, factor=pair, docked=docked, imported=inserted,
                      paired=paired, product=protein).named("l03b_nascent_cox1_arrest"),
    Access(pool=primed).named("l03b_arrested_cox1_ribosome_access"),
    Access(pool=docked).named("l03b_docked_cox1_ribosome_access"),
)
# Illustrative: with MT-CO1 message and both subunits present, withhold
# and restore COX4I1 import and follow free COX1, ND1 output and paired
# MITRAC.
start: dict[Stock, Quantity] = {primed: 0 * U, docked: 0 * U}
