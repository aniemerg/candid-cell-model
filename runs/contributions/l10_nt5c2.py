"""ATP-activated IMP hydrolysis feeds the inosine arm of PNP.

Compare IMPDH1 and PNP extents at matched IMP and different ATP.
Follow one purine through intracellular inosine and its downstream
base. Each hydrolysis releases one phosphate that PNP can consume.
ATP is an allosteric signal only. No extracellular NT5E access here.

R-HSA-74248 gives the substrate as (d)GMP or (d)IMP, so dGMP and dIMP
belong at this ATP-gated site and are added as two further competing
arms. dGMP comes from the l10_dck pool and leaves as the l10_pnp_dg
deoxyguanosine PNP consumes; dIMP comes from the l10_itpa pool that ITPA
and NME fill and leaves as the l10_ada1 deoxyinosine, which until now
had no cytosolic source from a nucleotide. Both therefore compete with
the ribo substrates for one capacity, and with dNT-1 (l10_nt5c_dc) and
rephosphorylation for the deoxy pools. dGMP keeps the ceiling already
published for it in l08_pync2; dIMP has this as its only consumer, so it
needs none and none is added. Deoxy occupancies are borrowed from the
matching ribonucleotides for want of measured values, and the hepatocyte
total of 49800 copies (PMID 35579278 EV2 Tab3 row 4501) still sets no U.
The two deoxy arms are implemented and parse-checked only, not run.

MAR04449 RHEA:27715. GMP from GMPS or cGMP hydrolysis can reach
PNP through guanosine, competing with GMPR and GUK1. Assume equal
apparent IMP and GMP affinity pending matched hydrolysis data.
MAR04705 RHEA:28531. Compare GMPS delivery at matched IMPDH1
input. Each XMP diverted returns one phosphate while retaining
one xanthosine. Leave its subsequent phosphorolysis unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_ada2 import inside
from runs.contributions.l01_pnp import guanosine
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l10_ada1 import di
from runs.contributions.l10_dck import dgmp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_itpa import dimp
from runs.contributions.l10_pnp_dg import dg
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp, xmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ImpHydrolysis(Component):
    source = (
        "P49902 RHEA:12484. PMID 1659319 human cytosolic nucleotidase "
        "also supports phosphotransfer. Borrow ATP-activated apparent "
        "IMP Km 20 micromolar as a hydrolysis proxy at 100 micromolar/U. "
        "Exclude acceptor transfer in the low-nucleoside limit. Following "
        "PMID 21396942 model only activator-bound activity, omitting the "
        "83 micromolar unactivated regime. Assume 1 U ATP midpoint and "
        "1/T saturated turnover, with Mg and water buffered."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    guanylate: Stock = reads_amount(U)
    guanosine: Stock = reads_amount(U)
    xmp: Stock = reads_amount(U)
    xanthosine: Stock = reads_amount(U)
    deoxyguanylate: Stock = reads_amount(U)
    deoxyguanosine: Stock = reads_amount(U)
    deoxyinosinate: Stock = reads_amount(U)
    deoxyinosine: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * signal / (1 * U + signal)
    # P49902 (PMIDs 10092873, 12907246) ranks XMP below IMP and GMP.
    # Assume fourfold weaker occupancy at equal maximal rates. The
    # hepatocyte total of 49800 copies (PMID 35579278) does not set U.
    _x = 0.25 * xmp
    # R-HSA-74248 names (d)GMP and (d)IMP, so the two deoxy analogues
    # share this site. No matched deoxy Km is in the supplied record, so
    # each is given its ribo counterpart's occupancy: borrowed, not
    # measured, and the conservative choice in both directions. They enter
    # the one denominator, so they take capacity rather than adding it.
    _load = (0.2 * U + substrate + guanylate + _x
             + deoxyguanylate + deoxyinosinate)
    release_x = cycle(rate=_capacity * _x / _load,
                      per_cycle=[move(1, xmp, xanthosine), form(1, phosphate)],
                      publish_extent=True)
    release = cycle(rate=_capacity * guanylate / _load,
                    per_cycle=[move(1, guanylate, guanosine), form(1, phosphate)],
                    publish_extent=True)
    hydrolyze = cycle(rate=_capacity * substrate / _load,
                      per_cycle=[move(1, substrate, product), form(1, phosphate)],
                      publish_extent=True)
    # One purine conserved and one phosphate returned, as in the ribo arms.
    release_dg = cycle(rate=_capacity * deoxyguanylate / _load,
                       per_cycle=[move(1, deoxyguanylate, deoxyguanosine),
                                  form(1, phosphate)],
                       publish_extent=True)
    release_di = cycle(rate=_capacity * deoxyinosinate / _load,
                       per_cycle=[move(1, deoxyinosinate, deoxyinosine),
                                  form(1, phosphate)],
                       publish_extent=True)


active = cell.stock(cytosol, "active_nt5c2_sites", U)
xanthosine = cell.stock(cytosol, "xanthosine", U)
reaction = ImpHydrolysis(enzyme=active, signal=atp_c, substrate=imp,
                         guanylate=gmp, guanosine=guanosine,
                         xmp=xmp, xanthosine=xanthosine,
                         deoxyguanylate=dgmp, deoxyguanosine=dg,
                         deoxyinosinate=dimp, deoxyinosine=di,
                         product=inside, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume maintenance of one U assembled sites."),
    degradation(active, 0.05 / T, source="Borrow PNP 20 T illustrative lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, xanthosine: 0 * U}
