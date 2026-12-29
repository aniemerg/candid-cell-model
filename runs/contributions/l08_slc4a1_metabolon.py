"""Band 3 exchanges cytosolic Cl- for extracellular HCO3-, and the CA2
it holds on its tail is what lets the bicarbonate limb run
(R-HSA-1247665, Reactome human release 99, "SLC4A1 exchanges cytosolic
Cl- for extracellular HCO3-").

What the cell already had, and what was missing. SLC4A1 is in the cell
only as cargo: l12_ank1 declares mobile_slc4a1 and the ankyrin-tethered
form and holds them to the spectrin skeleton, with no transport at all.
The anions on both sides are all declared -- cytosolic and extracellular
chloride (l06_slc6a14, through l08_ndcbe), cytosolic bicarbonate
(l11_aqp6) and extracellular bicarbonate (l02_slc4a7) -- and AE3, AE4,
NDCBE, SLC26A3 and prestin already move them, but the most abundant
anion exchanger in the human red cell did nothing. This gives it the
exchange in the direction Reactome states, chloride out for bicarbonate
in, which is the lung limb of the chloride shift.

Measured kinetics. Jennings and colleagues 1996, PMID 8972395 (one of
this event's references), measured band 3 Cl- exchange in human red
cells and resealed ghosts at 38 C by continuous flow: with external Cl-
varied at constant internal Cl- the flux is Michaelis-Menten with
K1/2o = 3.8 +/- 0.4 mM, and with both sides varied together
K1/2s = 106 +/- 13 mM, giving an intrinsic asymmetry of the unloaded
sites between 0.046 and 0.107 -- almost all unloaded sites face inward.
Converted at the 1 mM/U scale these modules use, the cytosolic loading
site gets 106 U and the outward-facing site 3.8 U. The second of those
was measured for chloride, not bicarbonate, and is used for the
extracellular bicarbonate site as a borrow; no bicarbonate half
saturation is reported there. The strong inward asymmetry is recorded
and is not separately parameterised: with a single ping-pong-style
product form, it is what the two very different half saturations
already express.

The partner that limits it, measured. Sterling, Reithmeier and Casey
2001, PMID 11606574, "A transport metabolon": the cytoplasmic
C-terminal domain of AE1 carries a binding site for carbonic anhydrase
II, and in transfected human HEK293 cells AE1-mediated Cl-/HCO3-
exchange fell 50-60% when endogenous carbonic anhydrase was inhibited
with acetazolamide, AE1 mutants unable to bind CAII retained only 10%
of wild-type activity, and displacing wild-type CAII with the
catalytically dead V143Y mutant inhibited AE1 by 61 +/- 4%. Sterling et
al. 2003, PMID 12933803, add the specificity: CA2 co-expression
enhanced wild-type Cl-/HCO3- exchange but not Cl-/Cl- exchange, and
tail mutants that cannot bind CA2 were inactive as Cl-/HCO3-
exchangers while exchanging Cl- for Cl- normally. So the requirement is
on the bicarbonate limb, read as metabolic channelling of HCO3- to
AE1's intracellular site, not as a general activation. That is why this
module makes the bicarbonate exchange run at a measured 0.1 of its full
rate on exchanger that holds no CA2, and at full rate on the
AE1:CA2 complex.

What changes over time, and the opposing changes. CA2 binds the
C-terminal tail of untethered band 3 to form the metabolon, and
releases again. The exchange then runs 1:1: one chloride leaves the
cytosol for the bath while one bicarbonate enters, so cytosolic
chloride and extracellular bicarbonate fall together while
extracellular chloride and cytosolic bicarbonate rise together. The
exchanger is read and retained, and no ATP is spent -- this is
gradient-driven antiport.

What uses the delivered cargo and the partner. The bicarbonate
delivered inward is the same cytosolic pool CA1 and CA2 dehydrate back
to CO2 (l06_ca1, l11_aqp6, whose zinc loading is resolved in
l08_ca_zinc), that YRDC consumes to make its threonylcarbamoyl donor
(l05_yrdc), and that NDCBE, AE4, prestin and SLC26A3 move. The
chloride handed out joins the extracellular pool those same exchangers
and SLC6A14 draw on. And the partner is itself a shared quantity: CA2
bound to a band 3 tail is CA2 not catalysing hydration in the cytosol,
so forming the metabolon trades bulk interconversion for channelled
transport -- the same enzyme, two uses. Tethering band 3 to ankyrin
(l12_ank1) takes protein out of the pool that can form a metabolon,
so a well-assembled skeleton lowers the channelled fraction here.

Conditional on cell state. l12_ank1 supplies no erythroid band 3 by
default and l11_aqp6 supplies no mature CA2 by default, so the route is
silent in the reference cell and is exercised by supplying both, which
is also how the measured contrast is reproduced: band 3 with CA2 against
band 3 without it.

Assumed, and what the fixed values absorb. Assumed: that the tethered
and untethered forms exchange anions alike, and that only the
untethered form takes CA2. The ankyrin site is on the N-terminal
cytoplasmic domain and the CA2 site on the C-terminal tail, so a
tethered protomer could in principle carry CA2 too; restricting the
metabolon to the untethered pool is a simplification that makes the
ankyrin partition visible and understates metabolon formation in a
well-anchored skeleton. Assumed too: the 1/(U T) capture and 2 T
residence of the CA2 contact, the cell's standard reader scales, since
neither paper reports an affinity; and the 1/T maximal exchange at
saturating substrates, which absorbs the real band 3 turnover -- the
fastest known for a transporter -- and every unstirred-layer and
voltage effect, since no conversion from flux in human red cells to
this model's time unit is attempted. Measured and used as measured:
the two half saturations and the 0.1 basal fraction. Dimerisation is
left implicit: PMID 12933803 shows CA2 on one protomer can serve the
adjacent one, so one U here counts a transporting unit, not a chain.
Zero starting amount means no metabolon formed yet, not an unknown
amount.

Ownership. l12_ank1 keeps the band 3 pools and their tethering,
l11_aqp6 keeps CA2's supply and retirement, l08_ca_zinc keeps its
metalation, and this module owns only the complex and the exchange.
No synthesis or degradation is added here; CA2 and band 3 held in the
complex are protected from loss while bound and return to pools their
owners retire.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs.contributions.l08_ndcbe import bicarbonate, chloride_in, chloride_out, outside
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_aqp6 import enzyme as ca2
from runs.contributions.l12_ank1 import anchored, mobile
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MetabolonContact(EffectorBinding):
    source = (
        "PMID 11606574: the AE1 cytoplasmic C-terminal domain carries a "
        "CAII binding site, and mutants that cannot bind it keep only "
        "10% of wild-type Cl-/HCO3- exchange. No affinity is reported, "
        "so borrow the cell's 1/(U T) capture and 2 T residence. CA2 "
        "taken here is CA2 not hydrating in the cytosol."
    )


class AnionExchange(Component):
    """One chloride out for one bicarbonate in, on all three forms.

    The complex runs at the full rate and bare exchanger at the measured
    basal fraction, which is specific to the bicarbonate limb. Both
    substrates saturate at their own measured half saturation and the
    exchanger is retained.
    """

    source = (
        "PMID 8972395, human red cells and resealed ghosts at 38 C: "
        "K1/2o 3.8 +/- 0.4 mM external Cl-, K1/2s 106 +/- 13 mM with "
        "both sides varied, unloaded-site asymmetry 0.046 to 0.107. "
        "Converted at 1 mM/U; the outward value is applied to "
        "bicarbonate as a borrow. PMID 11606574 and PMID 12933803 set "
        "the 0.1 basal fraction without bound CA2, which they show is "
        "specific to the Cl-/HCO3- limb. The 1/T maximum is assumed "
        "and absorbs the true turnover and all layer and voltage "
        "effects."
    )
    complexed: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    chloride_out: Stock = reads_amount(U)
    base_in: Stock = reads_amount(U)
    base_out: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    inside_half = parameter(106 * U, within=(0.001, 10000))
    outside_half = parameter(3.8 * U, within=(0.001, 10000))
    basal = parameter(0.1, within=(0, 1))
    _units = complexed + basal * (bare + tethered)
    exchange = cycle(
        rate=turnover * _units * chloride / (inside_half + chloride)
        * base_out / (outside_half + base_out),
        per_cycle=[move(1, chloride, chloride_out), move(1, base_out, base_in)],
        publish_extent=True,
    )


metabolon = cell.stock(cytosol, "slc4a1_ca2_metabolon", U)
parts: tuple[Component, ...] = (
    MetabolonContact(site=mobile, free=ca2, bound=metabolon).named("l08_slc4a1_ca2_contact"),
    AnionExchange(complexed=metabolon, bare=mobile, tethered=anchored,
                  chloride=chloride_in, chloride_out=chloride_out,
                  base_in=bicarbonate, base_out=outside).named("l08_slc4a1_anion_exchange"),
    Access(pool=metabolon).named("l08_slc4a1_ca2_metabolon_access"),
)
# Illustrative: supply erythroid band 3 and mature CA2, then compare
# cytosolic bicarbonate reaching YRDC, and cytosolic chloride, with the
# CA2 contact present and with it withheld, and at low against high
# ankyrin. Count each band 3 once across mobile, tethered and complexed,
# each CA2 once across free and complexed, and each anion once across
# both faces and both carbon forms.
start: dict[Stock, Quantity] = {metabolon: 0 * U}
