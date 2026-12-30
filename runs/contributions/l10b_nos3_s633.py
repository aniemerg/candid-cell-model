"""R-HSA-9861318. PKA marks eNOS at Ser633, the cAMP arm of the shear
response that works alongside the AKT arm at Ser1177.

Iring et al. 2019 (J Clin Invest 129:2775-2791, PMID 31205027) showed
that the endothelial mechanosensitive channel PIEZO1 mediates
shear-induced release of adrenomedullin, that adrenomedullin activates
its Gs-coupled receptor and raises cAMP, that the rise promotes
phosphorylation of eNOS at serine 633 through PKA and activates the
enzyme, and that this Gs/PKA route synergizes with the AKT route at
serine 1177. Endothelium-specific loss of adrenomedullin, its receptor
or G-alpha-s reduced flow-induced eNOS activation and vasodilation and
produced hypertension.

Why this cell is ready for it. l11_piezo1 holds the open shear-gated
channel, l11_adm_release holds mature adrenomedullin with its own
access policy, l03_pkig holds a free active PKA catalytic subunit that
PKIG competes for, and l07_klf2 holds the coupled NOS3 dimer that
l10_nos3_s1177 already marks at Ser1177 through scaffolded AKT1. The
cAMP arm had no representation at all, so flow could reach eNOS only
through AKT.

Enzyme and form. Reactome names PRKACB and PRKACG as the catalysts. This
cell holds one free catalytic subunit, the alpha form of l03_pkig, whose
competitive inhibition by PKI-gamma that module measured (PMID 9218452),
so that is the pool used; the three catalytic subunits are close
paralogues and no basis for separating them is available here. The
substrate is the bare coupled dimer of l07_klf2, which NOSTRIN, NOSIP,
HSP90 scaffolding and the caveolin hold of l10b_cav1_nos3_release also
draw on through the share l11_nostrin owns, so marking competes with
withdrawal and sequestration for the same enzyme.

What distinguishes the changed form. The marked dimer makes NO at a
lower calcium requirement, which is this cell's way of representing an
activated synthase, so at a given calcium level it supplies more NO to
the cytoglobin cycle and to everything downstream of l11_nos1. Because
the two marks sit on different dimer states here, the Ser633 route and
the Ser1177 route act in parallel on one shared dimer pool rather than
on one molecule, so they compete for substrate instead of synergizing as
measured. A doubly marked state is the obvious next step and is left for
whoever owns it.

Counts. One dimer per state, two ATP to ADP per marking for its two
chains, with the phosphates carried on the protein, as in l10_nos3_s1177.
The dimer is free, scaffolded, ternary, Ser1177-marked, caveolin-held or
Ser633-marked.

What the effective rates absorb. The marking rate absorbs the whole
PIEZO1, adrenomedullin, Gs and cAMP chain, none of whose steps this
module owns: a run that raises the PKA cohort is standing in for raising
flow. The return to the unmarked dimer is an effective first-order
dephosphorylation with no phosphatase assigned, unlike the Ser1177
route, where l10_nos3_s1177 names PP2A.

Optional context. With KLF2-driven NOS3 and a PKA pulse, compare NO
output and the dimer left for HSP90, NOSTRIN and caveolin, at low and
high calcium, and against the Ser1177 route on the same dimer pool.
Implemented from the equations and parse-checked only. No run has
exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l11_nos1 as nos
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l07_klf2 import EndothelialSynthase, active as dimer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser633Transfer(Component):
    source = (
        "R-HSA-9861318, PKA catalytic subunit on NOS3 P29474 Ser633. "
        "Measured, PMID 31205027: the cAMP rise downstream of "
        "PIEZO1-dependent adrenomedullin release promotes Ser633 "
        "phosphorylation through PKA and activates the enzyme, with the "
        "loss-of-function phenotypes in mice to match; the paper reports "
        "no rate or stoichiometry for the transfer. Measured, PMID "
        "9218452 as used in l03_pkig: PKI-gamma inhibits the catalytic "
        "alpha subunit competitively, which is why the free pool this "
        "reads is the contested one. Borrowed: the 1/(U² T) transfer scale "
        "and the two ATP per dimer of the Ser1177 marking in "
        "l10_nos3_s1177, so the two marks are not separated by a fitted "
        "rate, with the kinase retained and the rate linear in ATP as "
        "elsewhere in this cell. Assumed: a 0.1/T effective return to the "
        "unmarked dimer, the 10 T persistence used for short-lived marks "
        "here, standing in for an unassigned phosphatase; both chains are "
        "marked in one event. Not modeled: the Ser633 and Ser635 numbering "
        "difference between human and bovine enzyme, and any change in "
        "arginine or NADPH half points."
    )
    kinase: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * unmarked * atp,
        per_cycle=[move(1, unmarked, marked), move(2, atp, adp)],
        publish_extent=True,
    )
    unmark = flow(source=marked, target=unmarked, rate=removal * marked, publish_total=True)


class Ser633Synthase(EndothelialSynthase):
    source = (
        "PMID 31205027 reports activation of the enzyme by this mark but "
        "no kinetic parameter. Keep the l07_klf2 chemistry and limiting "
        "turnover unchanged and carry the activation as a lower calcium "
        "requirement, reusing the 0.5 U midpoint l10_enos_hsp90_akt "
        "adopted for the same purpose in place of the 1 U default. The "
        "magnitude is assumed and replaceable; only the direction, a "
        "synthase that is easier to activate, comes from the paper."
    )


marked = cell.stock(cytosol, "nos3_coupled_dimer_s633", U)
parts: tuple[Component, ...] = (
    Ser633Transfer(kinase=pka, unmarked=dimer, marked=marked, atp=atp_c,
                   adp=adp_c).named("l10b_nos3_ser633_marking"),
    Ser633Synthase(enzyme=marked, ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline,
                   reduced=nos.nadph, oxidized=nos.nadp, o2=nos.oxygen,
                   product=nos.nitric_oxide, half=0.5 * U).named("l10b_nos3_s633_synthase"),
)
# One new stock, declared and started here only. The coupled dimer, the
# PKA catalytic subunit, the nucleotides and every synthase substrate and
# product belong to l07_klf2, l03_pkig, l10_exchange and l11_nos1 with the
# policies their owners carry. The marked dimer is spent only by its own
# return, so it needs no policy. Nothing is marked before a PKA pulse.
start: dict[Stock, Quantity] = {marked: 0 * U}
