"""R-HSA-879585. FATP6, the third influx transporter of the SLC27 family.

The record gives three of the six FATPs an influx role for long-chain
fatty acids, FATP1, FATP4 and FATP6, all moving the prototypical oleate
from the extracellular region to the cytosol. Two of them are built:
FATP1 in l10_fatp1, with the C24 branch in l08_fatp1_c24 and the ER
arachidonate crossing in l08b_slc27a1_er_arachidonate, and FATP4 in
l08_fatp4, which carries oleate, palmitate, linoleate, arachidonate and
a stearidonate branch. FATP6 was absent, so the cardiac route of the
record had no protein at all.

Evidence by kind. Measured: PMID 12556534 (Gimeno et al. 2003, JBC)
characterised this heart-specific fatty acid transport protein and
localised it to cardiac myocytes, which is the basis for the cohort
here; the record's other references cover FATP1 (PMID 12235169) and
FATP4 (PMID 9878842, PMID 10518211), both already in the cell. Borrowed:
the rate. The symmetric permeability is 0.5/(U T) per unit transporter,
so one surface U reproduces the 0.5/T first-order ER-face passage that
l08_fatp4 borrows and that l08b_slc27a1_er_arachidonate reuses, keeping
the three SLC27 routes on one scale. Assumed: equal effective volumes on
the two sides, so equal amounts give no net flux and the standing
amounts set the direction; and no saturation, which the dilute
low-occupancy regime of the neighbouring files also assumes. Unknown,
not zero: no Km, turnover number or cardiac abundance for human FATP6 is
used, and no counter-ion, proton or nucleotide is coupled to the
crossing, since the record couples none.

No ligation here. l10_fatp1 and l08_fatp4 both attach an acyl-CoA
synthetase step to their transporter, which is how a FATP traps what it
brings in. Whether FATP6 has that activity is not settled by the work
cited, so none is assigned: this file moves the acid only. The acid it
delivers is the same cytosolic oleate pool that ACSL1 in l06_acsl1_oleate
ligates and that l08_fatp4 traps as oleoyl-CoA, so the trapping that a
vectorial model would put inside FATP6 is done by those owners instead,
and the ligation extent there is where the delivered acid shows up. That
is an explicit lump, not an absence of the chemistry.

Only oleate. The record says these transporters are believed to carry
long-chain acids beyond ten carbons but have been shown to carry oleate,
so only the oleate leg is built. The exchangeable palmitate bath of
l08_fabp1 and the other acid pools are left alone, which keeps this file
to one new draw.

What changes and who sees it. The external oleate pool of l08_fatp4
falls while the cytosolic oleate of l01_lipe rises, and the reverse when
the inside is the fuller side. That bath is also drawn by the FATP4 route
and had no allocation policy, so one is added at its declaration there.
On the inside, ACSL1 ligation in l06_acsl1_oleate, FATP4 trapping, the
FABP1 carrier of l08_fatp4 and the CPT1 shuttle all draw the same oleate
under the policy l06_acsl1_oleate placed on it, so a cardiac FATP6 pulse
reaches beta-oxidation and the acylglycerol routes through them. The
transporter is read and retained.

The cohort is conditional. PMID 12556534 puts FATP6 in cardiac myocytes,
so it starts empty with no supply, the convention these files use for a
tissue-restricted protein; supply it together with a bath pulse to run
the route. That zero is a scenario choice, not a claim that the protein
is absent.

Compare cytosolic oleate, oleoyl-CoA and CPT1 delivery at matched ACSL1
as surface FATP6 varies, including zero, and against FATP4 present and
absent on the same bath. Count oleate across bath, cytosol, the FABP1
carrier states and the thioester. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_lipe import oleate
from runs.contributions.l08_fatp4 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FattyAcidEntry(Component):
    source = (
        "R-HSA-879585 with PMID 12556534 for FATP6 in cardiac myocytes. "
        "Symmetric dilute passage at 0.5/(U T) per unit transporter, the "
        "l08_fatp4 ER-face scale, with equal effective volumes, no "
        "saturation and no coupled ion or nucleotide. The transporter is "
        "read and retained, and no acyl-CoA synthetase step is assigned "
        "to it. This repeats the carrier-dependent symmetric shape used "
        "for RHAG in l08b_rhag_co2 and GLUT4 in l08_trarg1, neither of "
        "which is about a fatty acid, rather than reusing either class."
    )
    transporter: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    inward = flow(source=bath, target=free, rate=permeability * transporter * bath,
                  publish_total=True)
    outward = flow(source=free, target=bath, rate=permeability * transporter * free,
                   publish_total=True)


# Declared here with its starting amount: the cardiac surface cohort,
# empty until supplied.
surface = cell.stock(cytosol, "surface_slc27a6", U)
parts: tuple[Component, ...] = (
    FattyAcidEntry(transporter=surface, bath=outside, free=oleate).named("l08b_fatp6_oleate_entry"),
    synthesis(surface, 0 * U / T, source="Cardiac myocyte cohort only, no ongoing supply."),
    degradation(surface, 0.1 / T, source="Borrow the 10 T surface residence of l10_fatp1."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
