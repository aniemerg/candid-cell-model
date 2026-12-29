"""The basolateral GLUT9a cohort that exports urate also carries Fru and Glc.

Reactome R-HSA-429036 (human release 99, Cellular hexose transport) is
"SLC2A9 transports Fru, Glc, urate", with SLC2A9 Q9NRM0 as the sole catalyst.
The urate leg of that event is already in the cell: l08_glut9 declares the
long-GLUT9a basolateral cohort `basolateral_glut9a`, moves cytosolic urate
(declared by l11_urat1) to its own `interstitial_urate` pool, and owns the
one allocation policy on cytosolic urate. The two hexose legs named in the
same event are not anywhere. This module adds them on that same cohort, so
the carrier that l08_glut9 supplies and retires now has a sugar consequence
as well as a urate one.

What changes over time, and what another component sees. Cytosolic fructose
falls and `interstitial_fructose` rises, so fructose that GLUT5 brought
across the apical face in l11_glut5 now has a second basolateral exit beside
GLUT2 in l08_glut2, competing with ketohexokinase in l10_khk for the same
cytosolic pool: a larger GLUT9a cohort means less F1P, less aldolase B flux
in l10_aldob and a smaller KHK ATP debit. Glucose moves between the cytosolic
pool and the extracellular pool l08_trarg1 declares. As l08_glut2 argued for
its own basolateral glucose exit, that bath is reused rather than declaring a
second extracellular compartment, so what leaves here is what GLUT1 (l08_glut1)
and GLUT4 (l08_trarg1) can take back up, and what stays inside is what
hexokinase takes. No stock, starting amount or allocation policy is declared
here: every pool used already has exactly one owner and one policy
(`cytosolic_glucose_access` and `outside_glucose_access` in l08_trarg1,
`cytosolic_fructose_access` in l10_khk, `interstitial_fructose_access` in
l08_glut2, and cytosolic urate's in l08_glut9). Those four pools already have
many spenders, so adding a further policy to any of them would change
behaviour for modules well outside this event; the single denominator below
is instead written so this component never needs one of its own.

Measured, in this event's own references. PMID 14739288 (Augustin et al.,
J Biol Chem 279:16229, 2004) is the GLUT9/GLUT9DeltaN characterisation that
established hexose transport by human SLC2A9 in Xenopus oocytes: the long and
short isoforms differ in trafficking, and the long isoform used here is the
basolateral one, which is why the cohort of l08_glut9 is the right one to
extend. PMID 10860667 (Phay et al., Genomics 66:217, 2000) is the cloning and
tissue distribution, kidney and liver, consistent with the hepatocyte figure
in the packet. PMID 18327257 (Vitart et al., Nat Genet 40:437, 2008) is the
urate leg and is already used by l08_glut9. The oocyte work establishes that
both hexoses are carried; it does not settle an apparent Km for either one on
the same footing as the 900 uM urate midpoint l08_glut9 adopted.

Borrowed, and marked as borrowed rather than measured for GLUT9. The hexose
half-point here is the 6 mM fructose Km that l11_glut5 carries for human
GLUT5 in oocytes (Burant et al., doi:10.1016/S0021-9258(18)42067-4), at the
1 mM per U scale both l10_khk and l08_glut9 use, giving 6 U. It is used for
glucose as well as fructose: GLUT9 is a low-affinity hexose carrier, and
splitting the two sugars onto separate measured midpoints would imply a
discrimination the oocyte data for this protein do not support. A reader who
wants the two separated should replace this single `km` with two, not rescale
it. Turnover is the same illustrative 1/T per carrier equivalent that
l08_glut9, l08_glut2 and l11_glut5 all use.

Assumed. Equal effective volumes on the two faces, reversible uniport at the
zero-voltage limit with no proton or sodium coupling at the basolateral face,
and no exchange acceleration. Following l08_glut2 for the same protein family,
all pools on both faces enter one occupancy denominator, because a uniporter
presents one substrate site at a time; cytosolic urate is read into that
denominator too and nothing is taken from it, which is how urate and sugar
compete for the one translocation pathway of this cohort. The converse
coupling is not represented: the urate legs in l08_glut9 do not see the sugar
amounts, so the trans-stimulation of urate movement by hexoses reported for
GLUT9 appears here only as sugars slowing when urate is high, not as urate
moving faster when sugars are present. Closing that would mean rewriting
another owner's rate, and is left for whoever next touches l08_glut9.

What the fixed amount absorbs. This module adds no synthesis or degradation:
the cohort's supply (0 U/T, an optional pulse) and its 0.1/T retirement stay
with their one owner in l08_glut9, and the cohort starts empty there, which is
a deliberate zero for the reference scenario and not an unknown. So these legs
are conditional on that cohort existing at all, exactly as the urate leg is.
For scale when a pulse is set: the packet's primary human hepatocyte figure is
2.46e4 total SLC2A9 copies per cell (Niu et al., PMID 35579278, EV2 Tab3 row
9390), a whole-cell total over all isoforms and compartments, so the fraction
that is long GLUT9a at the basolateral surface, and hence the carrier amount
in U, is not fixed by it.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_glut2 import interstitial_fructose
from runs.contributions.l08_glut9 import carrier
from runs.contributions.l08_trarg1 import glucose, outside as glucose_out
from runs.contributions.l10_khk import fructose
from runs.contributions.l11_urat1 import urate


class BasolateralHexose(Component):
    source = (
        "Q9NRM0 R-HSA-429036, PMID 14739288 long GLUT9a hexose transport in "
        "Xenopus oocytes. Borrow the 6 mM GLUT5 fructose Km of l11_glut5 as a "
        "low-affinity hexose midpoint for both sugars at 1 mM/U; this is not a "
        "measured GLUT9 Km. Borrow 1/T saturated turnover per carrier "
        "equivalent as in l08_glut9. Assume reversible uniport, equal "
        "effective volumes, one substrate site shared by both hexoses and "
        "urate, no Na or proton coupling and no exchange acceleration."
    )
    carrier: Stock = reads_amount(U)
    glc_i: Stock = reads_amount(U)
    glc_o: Stock = reads_amount(U)
    fru_i: Stock = reads_amount(U)
    fru_o: Stock = reads_amount(U)
    # Read and never drawn on: urate occupancy of the same site slows the
    # sugar legs. Its draws and its one policy stay with l08_glut9.
    urate_i: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(6 * U, within=(0.001, 1000))
    # One outward-facing site for everything the cohort carries, so km is
    # never alone in the denominator and no pool here can empty it.
    _rate = turnover * carrier / (km + glc_i + glc_o + fru_i + fru_o + urate_i)
    export_glc = cycle(rate=_rate * glc_i, per_cycle=[move(1, glc_i, glc_o)], publish_extent=True)
    return_glc = cycle(rate=_rate * glc_o, per_cycle=[move(1, glc_o, glc_i)], publish_extent=True)
    export_fru = cycle(rate=_rate * fru_i, per_cycle=[move(1, fru_i, fru_o)], publish_extent=True)
    return_fru = cycle(rate=_rate * fru_o, per_cycle=[move(1, fru_o, fru_i)], publish_extent=True)


route = BasolateralHexose(
    carrier=carrier,
    glc_i=glucose,
    glc_o=glucose_out,
    fru_i=fructose,
    fru_o=interstitial_fructose,
    urate_i=urate,
).named("l08b_glut9_hexose_exchange")
# The carrier is read and retained, and every pool keeps the single policy,
# declaration and starting amount its own owner gives it, so this leg declares
# no stock and adds no policy.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
