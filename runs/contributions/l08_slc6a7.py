"""PROT brings L-proline in across the plasma membrane, into the same
cytosolic pool that charges tRNA-Pro.

R-HSA-444100 (Reactome human release 99, SLC-mediated transport of
neurotransmitters): PROT mediates L-proline uptake, catalyst group SLC6A7
Q99884, referencing PMID 7651355.

What the cell had. l06_pat1 owns the cytosolic `proline` pool and spends
it: EPRS1 charges tRNA-Pro from it, which the late-proline demand of
l06_eif5a then meets at the ribosome. The pool is filled from inside only
-- PAT1 exporting lysosomal proline, prolidase (l10_pepd) splitting
glycyl-L-proline, and in the matrix PYCR2 making proline on its own pool.
There was no transport across the plasma membrane at all, so extracellular
proline could not reach translation. SLC6A7 is referenced in l08_b0at2
(which leaves chloride available for it and borrows its 10 T lifetime) but
was never declared.

What changes, and what another component sees. The external pool declared
here falls as l06_pat1's cytosolic pool rises, one proline each way, and
one Na+ and one Cl- enter with it, so the sodium pump's load and the
chloride pools of l06_slc6a14 move in the same event -- the same two
gradients B0AT2 and the other SLC6 carriers in this cell draw on. The
cytosolic rise is read downstream by EPRS1 charging and so by proline
incorporation, which is the use of the delivered cargo; the carrier itself
is retained and recycled, counted as a surface cohort.

Quantities. Measured: Na+- and Cl--dependent, high-affinity L-proline
uptake by the brain-specific transporter PROT (PMID 7651355, Shafqat et
al. 1995, heterologous expression), with an apparent proline Km of about
10 micromolar. Borrowed: the 1 micromolar per external U mapping that
l08_b0at2 uses for proline, giving the 10 U half-saturation below, so the
two proline carriers read external concentration on one scale; its 1 U
sodium midpoint and 1/T saturated turnover; and the 10 T carrier residence
it attributes to SLC6A7. Assumed: one Na+ and one Cl- per proline, the
common SLC6 stoichiometry, since that paper establishes the dependence on
both ions but no coupling ratio is used here; a constant external supply
over the episode; and that the whole declared cohort is competent and
surface-exposed. PROT is brain-specific, so this is a conditional
neuronal cohort like the other tissue-restricted carriers here; the
effective synthesis absorbs its expression, delivery and recycling, and
the turnover absorbs membrane potential, which is not represented, so no
pH, voltage or net-charge prediction follows. Implemented without
execution on the illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_pat1 import free as cytosolic
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlineUptake(Component):
    source = (
        "PMID 7651355: high-affinity, Na+- and Cl--dependent L-proline "
        "uptake by PROT (Q99884), apparent Km about 10 micromolar. At "
        "l08_b0at2's 1 micromolar/U proline mapping that is a 10 U "
        "half-saturation; borrow its 1 U sodium midpoint and 1/T "
        "saturated turnover at unit carrier so the two proline carriers "
        "meet the bath on equal terms. Assume one Na+ and one Cl- per "
        "proline: both dependencies are measured, the ratio is not used "
        "from that paper. Neither denominator can vanish. The rate "
        "absorbs membrane potential and the surface fraction of the "
        "carrier, so no voltage or net-charge claim is made."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(10 * U, nonnegative=True)
    na_half = parameter(1 * U, nonnegative=True)
    uptake = cycle(
        rate=turnover * carrier * (bath / (bath + half)) * (na_o / (na_o + na_half)),
        per_cycle=[move(1, bath, delivered), move(1, na_o, na_i), move(1, cl_o, cl_i)],
        publish_extent=True,
    )


# External proline and the surface PROT cohort. The cytosolic destination
# is l06_pat1's `proline`, which that module owns and spends; this fills it.
bath = cell.stock(cytosol, "outside_l_proline", U)
carrier = cell.stock(cytosol, "surface_slc6a7", U)
parts: tuple[Component, ...] = (
    Access(pool=bath).named("l08_slc6a7_bath_access"),
    ProlineUptake(carrier=carrier, bath=bath, delivered=cytosolic,
                  na_o=sodium_out, na_i=sodium_in, cl_o=chloride_out,
                  cl_i=chloride_in).named("l08_slc6a7_proline_uptake"),
    synthesis(carrier, 0 * U / T, source=(
        "Optional conditional neuronal cohort. Zero by default: PROT is "
        "brain-specific (PMID 7651355) and no abundance accompanied the "
        "event, so the 1 U starting cohort stands for a present carrier "
        "and this leaves the comparison between carrier and no carrier.")),
    degradation(carrier, 0.1 / T, source=(
        "Borrow the 10 T SLC6A7 residence l08_b0at2 already attributes to "
        "this carrier, so the two modules agree on one lifetime.")),
)
start: dict[Stock, Quantity] = {bath: 10 * U, carrier: 1 * U}
