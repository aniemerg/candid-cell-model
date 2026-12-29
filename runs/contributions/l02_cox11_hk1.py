"""Q9Y6N1. Cytosolic COX11 precursor between RANBP2, HK1 and import.

The copper relay of mature COX11 to the CuB site is already in
l02_cox19 and l02_coa5 (PMID 35750769). This adds the step before it.
PMID 17069463 (Aslanukov 2006, mouse tissues and purified proteins):
the leucine-rich domain of RanBP2 binds Cox11 and hexokinase I, Cox11
strongly inhibits HKI, RanBP2 counteracts that and chaperones
intermediate and mature Cox11 folding species. RanBP2 haploinsufficiency
lowers HKI and ATP in the CNS. PMID 34400285 (Shibata 2021, GST
pull-down): a human RANBP2 variant binds COX11 less. Abstracts give
directions only. Borrowed from mouse for the human cell.

Follow the client. A newly made precursor can hold one active HK1 in
an inactive pair, lowering glucose trapping in l10_agl. Pore RANBP2,
read as a retained catalyst on the cytoplasmic filaments, converts
free or HK1-bound precursor to an import-competent form and frees the
kinase. Competent precursor enters the inner membrane and becomes one
vacant IMS COX11 site of l02_cox19. Compare G6P formation, vacant
sites and CuB delivery at matched precursor supply as RANBP2 varies.

Use this supply or the optional mature site supply of l02_cox19, not
both. Nothing happens without a precursor supply. The packet's
hepatocyte abundance (4.4e4 copies per cell, median of 3, Niu et al.
PMID 35579278) is measured mature protein in another cell type and is
not used to scale the precursor. The reported metal-toxicity coupling
with ACDP4 (PMID 15840172) is not represented. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox19 import vacant
from runs.contributions.l08_hnrnpc import ranbp2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import hk1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrecursorChaperoning(Component):
    source = (
        "PMID 17069463. Assumed: one precursor per HK1, full loss of "
        "activity while paired, 1/(U T) pairing and 2 T residence. "
        "Assumed: RANBP2 acts alike on free and paired precursor at "
        "1/(U T) and is not held, so the coefficient absorbs domain "
        "occupancy and release. Unassisted folding at 0.05/T keeps a "
        "slow route when RANBP2 is low. Import at 0.5/T lumps TIM23 "
        "passage, presequence removal and membrane insertion with "
        "permissive potential. One site equivalent per imported chain. "
        "No measured rates."
    )
    chaperone: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=binding * nascent * kinase,
                    per_cycle=[move(1, nascent, blocked), spend(1, kinase)], publish_extent=True)
    dissociate = cycle(rate=release * blocked,
                       per_cycle=[move(1, blocked, nascent), form(1, kinase)])
    fold = flow(source=nascent, target=competent, rate=assisted * chaperone * nascent)
    settle = flow(source=nascent, target=competent, rate=basal * nascent)
    relieve = cycle(rate=assisted * chaperone * blocked,
                    per_cycle=[move(1, blocked, competent), form(1, kinase)], publish_extent=True)
    enter = flow(source=competent, target=site, rate=transit * competent, publish_total=True)


nascent, blocked, competent = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_cox11_precursor", "cox11_precursor_hk1", "import_competent_cox11_precursor",
))
parts: tuple[Component, ...] = (
    synthesis(nascent, 0 * U / T, source="Optional COX11 precursor supply. Rate not supplied."),
    degradation(nascent, 0.1 / T, source="Assume a 10 T unbound precursor lifetime."),
    Access(pool=nascent).named("l02b_cox11_precursor_access"),
    Access(pool=blocked).named("l02b_cox11_hk1_access"),
    PrecursorChaperoning(chaperone=ranbp2, nascent=nascent, kinase=hk1, blocked=blocked,
                         competent=competent, site=vacant).named("l02b_cox11_precursor_route"),
)
# Blocked holds one precursor and one HK1 outside the active kinase
# pool. Precursor + blocked + competent + imported sites is conserved
# apart from loss of the free precursor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
