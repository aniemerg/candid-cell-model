"""AS160 held on vesicle IRAP keeps Rab14 off, until AKT2 marks it.

R-HSA-1445133 (Reactome human release 99) is the state p-5S,T642-AS160:IRAP
on the cytoplasmic vesicle membrane, in the translocation of SLC2A4 (GLUT4)
to the plasma membrane, with TBC1D4 (O60343) and LNPEP (Q9UIQ6) as
participants. Its references PMID 15919790 and 17369524 come from the
packet and are read as data. The mechanism rests on

  PMID 12637568 (Sano, Kane, Sano, Miinea, Asara, Lane, Garner, Lienhard,
  J Biol Chem 2003 278:14599-14602): AS160 is an AKT substrate and a Rab
  GAP, and its insulin-stimulated phosphorylation, Thr642 among the sites,
  is what permits GLUT4 translocation; and
  PMID 15896714 (Miinea, Sano, Kane, Sano, Kanzaki, Hou, Lienhard, Biochem
  J 2005 391:87-93): the AS160 GAP domain is active on RAB2A, RAB8A, RAB10
  and RAB14, which is why RAB14 is the target used here.

What this adds. l11_rab14_glut4 already runs the RAB14 arm: GTP-RAB14
captures internal GLUT4 into an engaged vesicle, and the exocyst handoff
delivers it with one hydrolysis. Nothing opposed that capture, so the
cohort had no brake and no insulin dependence. TBC1D4 was not in this cell
at all. Here AS160 is tethered to IRAP on the vesicle, the tethered
unphosphorylated form hydrolyses the RAB14 on an engaged vesicle and sends
the cargo back to the internal pool, and active AKT2, the pool l11_c2cd5
supplies and l11_synip also uses, phosphorylates the tethered AS160 into the
state this entry names. The phosphorylated form no longer hydrolyses, so
engaged vesicles survive to reach the exocyst.

Free and assembled participants at the right membrane. Free vesicle IRAP,
free AS160, the unphosphorylated pair and the phosphorylated pair are all
counted, and the pair holds one of each. The GLUT4 vesicle IRAP declared
here is deliberately separate from the surface aminopeptidase cohort of
l09_lnpep: that is where this pool would arrive after fusion, and the link
between them is not wired, so it is unknown here rather than zero.

What another component sees. Engaged vesicles are now contested: the
exocyst handoff of l11_rab14_glut4 and the GAP here both draw on them, and
that stock gets its one allocation policy with this change. Each hydrolysis
returns one GLUT4 to the internal pool of l08_trarg1 and one RAB14 to the
GDP pool of l11_rab14, which DENND6A exchange then has to reload, so the
brake costs GTP through that route and lowers surface glucose transport.
Phosphorylation spends one ATP from the shared cytosolic pool per tethered
AS160 and reads the same active AKT2 that releases Synip from STX4 in
l11_synip, so the two insulin steps compete for that kinase.

Counts. One IRAP and one AS160 per pair; one phosphate per marked pair,
standing for the several AKT sites; one RAB14 and one GLUT4 in each engaged
vesicle, as l11_rab14_glut4 counts them, with one phosphate released per
hydrolysis. Silent by default: both cohorts rest at 0 U with optional
supplies, so the existing RAB14 route is unchanged until AS160 and vesicle
IRAP are supplied.

Suggested comparison, not run here: at a supplied AS160 and IRAP cohort,
vary active AKT2 and follow engaged vesicles, exocyst handoff, internal
GLUT4 and GDP-RAB14, against the same run with AS160 at 0.

Values. Measured: hepatocyte TBC1D4 at 3.3e+04 copies/cell (PMID 35579278
EV2 Tab3 row 2435), a whole-cell value with no mapping to U, and liver is
not the adipocyte context l11_rab14_glut4 names, so it sets no amount here;
the target specificity of the GAP domain (PMID 15896714) and the AKT
dependence (PMID 12637568) are the qualitative content used. No rate
constant for the GAP on RAB14, for the IRAP contact or for the
phosphorylation was found. Borrowed: 1/(U T) contact and 2 T residence for
the tether, this cell's common scale; 1/(U T) hydrolysis per tethered GAP
at unit substrate, matching the unit capture and handoff rates of
l11_rab14_glut4 so the brake and the delivery are comparable; 1/(U U T)
transfer at unit kinase and ATP, the scale l11_synip uses for the same
kinase; a 10 T free lifetime for both cohorts. Assumed: one effective
phosphate for the group of AKT sites, with no site order resolved, which is
the main lumping here; phosphorylation stops the GAP without releasing the
pair, which is the state this entry names, so the 14-3-3-dependent release
in the related events is left to its owner; only the RAB14 arm is braked,
since RAB10 and RAB8A have no engaged state in this cell; no dephosphorylation
of the marked pair over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_trarg1 import internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_c2cd5 import akt2
from runs.contributions.l11_rab14 import inactive
from runs.contributions.l11_rab14_glut4 import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IrapTether(Component):
    source = (
        "R-HSA-1445133 with the packet references for the AS160-IRAP "
        "interaction on GLUT4 vesicles. Assume one AS160 per IRAP, a "
        "1/(U T) contact and 2 T residence, this cell's common scale for "
        "such contacts, with no affinity reported. Only the tethered form "
        "acts on vesicle Rab14."
    )
    receptor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * gap,
                 per_cycle=[move(1, receptor, pair), spend(1, gap)])
    detach = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, receptor), form(1, gap)])


class VesicleRabBrake(Component):
    source = (
        "PMID 15896714 for RAB14 as an AS160 GAP substrate, with "
        "PMID 12637568 for the AKT switch. Borrow the unit capture and "
        "handoff scale of l11_rab14_glut4, 1/(U T) at unit substrate, so "
        "the brake and the delivery are comparable. The GAP is retained; "
        "the vesicle returns its cargo to the internal pool and its Rab to "
        "the GDP pool, with one phosphate released. Water buffered. The "
        "marked pair has no activity, which is the switch itself."
    )
    pair: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    strip = cycle(rate=hydrolysis * pair * vesicle,
                  per_cycle=[move(1, vesicle, cargo), form(1, resting), form(1, pi)],
                  publish_extent=True)


class AktMark(Component):
    source = (
        "PMID 12637568 insulin-stimulated AKT phosphorylation of AS160, "
        "Thr642 among the sites. Select the active AKT2 cohort of "
        "l11_c2cd5, as l11_synip does, and borrow its 1/(U U T) transfer "
        "at unit kinase and ATP. Resolve one effective phosphate for the "
        "group of sites. The kinase is read and retained."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * donor,
                 per_cycle=[move(1, plain, marked), move(1, donor, spent)],
                 publish_extent=True)


receptor, gap, pair, marked = (
    cell.stock(cytosol, name, U) for name in (
        "glut4_vesicle_lnpep", "free_tbc1d4", "lnpep_tbc1d4",
        "lnpep_p_s588_t642_tbc1d4",
    )
)
parts: tuple[Component, ...] = (
    IrapTether(receptor=receptor, gap=gap, pair=pair).named("l11_as160_irap_tether"),
    VesicleRabBrake(pair=pair, vesicle=engaged, cargo=internal, resting=inactive,
                    pi=phosphate_c).named("l11_as160_rab14_brake"),
    AktMark(kinase=akt2, plain=pair, marked=marked, donor=atp_c,
            spent=adp_c).named("l11_as160_akt2_mark"),
    # Release and marking both draw on the tethered pair.
    Access(pool=pair).named("lnpep_tbc1d4_access"),
    *(part for stock, label in ((receptor, "vesicle LNPEP"), (gap, "AS160")) for part in (
        synthesis(stock, 0 * U / T, source="Optional adipocyte " + label + " cohort."),
        degradation(stock, 0.1 / T, source="Assume a 10 T free lifetime for this cohort."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, gap, pair, marked)}

parts = (*parts, *shared_draws(receptor, gap))
