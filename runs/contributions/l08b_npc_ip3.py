"""R-HSA-1855190. Put Ins(1,4,5)P3 where the nuclear multikinase is.

The record moves Ins(1,4,5)P3 from the cytosol to the nucleus, and the
catalyst group Reactome gives it is the nuclear pore: AAAS, NDC1,
NUP107, NUP133, NUP155 and NUP160. The cell had no soluble inositol
phosphate in the nucleus at all, which left an awkward seam: l02_ipmk
declares its active IPMK in the nucleus, with a balanced supply and a
1 U reference amount, and both l10_itpk1_branch and l10_ipmk_five then
read that nuclear enzyme to act on cytosolic inositol phosphates.
l10_ipmk_five says as much when it asks that nuclear Ins(1,4,5,6)P4 be
kept separate from its cytosolic substrate. This file gives the nucleus
its own Ins(1,4,5)P3, so the nuclear enzyme has a substrate in its own
compartment, and returns the product to the cytosol so nothing
dead-ends there.

Evidence by kind. Measured: PMID 12747803 and PMID 12027805, the
record's references, for inositol phosphates crossing between cytosol
and nucleus through the pore; PMID 16293229, already carried by
l10_ipmk_five, for human IPMK phosphorylating an inositol phosphate,
which is the activity used here; the nuclear localisation of IPMK is
l02_ipmk's own assignment, from Q8NFU5. Borrowed: the kinase scale,
0.5/T at unit ATP with a 1 U substrate midpoint, which is exactly what
l10_ipmk_five assumes for its 3-kinase step, so the nuclear and
cytosolic branches turn over on one scale. Assumed: the passage rate,
0.5/T each way, half the unit-input scale of these files, chosen so
crossing is fast against the kinase step rather than measured, and
symmetric so equal amounts give no net flux and the standing amounts
set the direction; and that the nuclear pool and the cytosolic pool
compete for the one nuclear IPMK amount without either excluding the
other, since each step is first order in its own substrate.

The pore is an unknown here, not a zero. No rate, selectivity or
capacity is taken from the nucleoporin catalyst group, and no pore stock
is read: l08_npc_seed builds postmitotic assembly sites rather than a
conducting-pore capacity, and reading an assembly intermediate as the
conducting channel would be wrong. So the crossing is an effective
first-order step with no protein on either leg, the same treatment
l08_ip6_er_entry gives the unidentified carrier that takes InsP6 into
the ER lumen, and it should be replaced when a conducting-pore capacity
exists to read. Diffusion of a small solute through an open pore is the
usual reading of this record, so no energy or gradient is assigned.

What changes and who sees it. Cytosolic Ins(1,4,5)P3 and the nuclear
pool move against each other, and so do nuclear and cytosolic
Ins(1,3,4,5)P4 on the return leg. On the cytosolic side the IP3 pool is
l05_bdkrb2's, drawn by ITPKB in l12_itpkb, by the minor 6-kinase branch
of l10_ipmk_five, by the ITPK1 routing of l10_itpk1_branch and by the
receptors, so the nucleus now competes with all of them for the same
second messenger; that pool had no allocation policy while several
components spent it, so one is added at its declaration. The returning
IP4 joins the cytosolic Ins(1,3,4,5)P4 of l12_itpkb, which ITPKA,
RASA2, RASA3, ITPKC and the ITPK1 branch already read under the policy
l10_itpk1_branch placed on it, so what the nucleus makes is used.

What uses the delivered cargo. The nuclear IPMK of l02_ipmk, which this
file reads and retains without touching its supply or its loss, so
changing IPMK there changes both the SF-1 lipid route it already runs
and this soluble step. One ATP becomes one ADP per phosphate added, on
the shared cytosolic nucleotide pools, as the nuclear and cytosolic
nucleotide pools are not separated in this cell.

Not included. The 3-kinase product is taken as Ins(1,3,4,5)P4 only; the
further IPMK activities, the nuclear phosphatases that would remove the
phosphate again, and any nuclear-specific binding of either species are
left out. Both nuclear pools start empty, which is a scenario with no
nuclear inositol phosphate rather than an unknown, and with no cytosolic
IP3 pulse nothing crosses.

Compare nuclear and cytosolic Ins(1,4,5)P3, both Ins(1,3,4,5)P4 pools
and ITPKA access at matched nuclear IPMK as a cytosolic IP3 pulse is
supplied, and again with the passage rate at zero to separate crossing
from phosphorylation. Count the inositol ring across both compartments
in both species. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_ipmk import enzyme as ipmk
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_itpkb import ip4
from runs.nuclear_inventory import cell, nucleus


class PoreEquilibration(Component):
    source = (
        "R-HSA-1855190 and R-HSA-1855168 with PMID 12747803 and PMID "
        "12027805 for inositol phosphates crossing the pore. No carrier "
        "stock, rate or selectivity is taken from the nucleoporin "
        "catalyst group, which stays an unknown. Effective first order "
        "each way at an assumed 0.5/T, symmetric, with equal effective "
        "volumes, so equal amounts give no net flux. No energy or "
        "gradient is assigned to a small solute through an open pore."
    )
    cytosolic: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    passage = parameter(0.5 / T, nonnegative=True)
    inward = flow(source=cytosolic, target=nuclear, rate=passage * cytosolic,
                  publish_total=True)
    outward = flow(source=nuclear, target=cytosolic, rate=passage * nuclear,
                   publish_total=True)


class NuclearThreeKinase(Component):
    source = (
        "PMID 16293229 for human IPMK inositol phosphate kinase activity "
        "and Q8NFU5 with l02_ipmk for its nuclear location. Borrow the "
        "0.5/T at unit ATP and 1 U substrate midpoint that "
        "l10_ipmk_five assumes for its 3-kinase step. One ATP to ADP per "
        "phosphate added, magnesium and water buffered, the kinase read "
        "and retained. The cytosolic substrates the same enzyme is read "
        "for elsewhere are not excluded by this step."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    addition = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    phosphorylate = cycle(
        rate=addition * kinase * atp * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


# Declared here with their starting amounts: the two nuclear soluble
# inositol phosphates the cell did not have. Both start empty.
nuclear_ip3 = cell.stock(nucleus, "nuclear_inositol_145_trisphosphate", U)
nuclear_ip4 = cell.stock(nucleus, "nuclear_inositol_1345_tetrakisphosphate", U)
parts: tuple[Component, ...] = (
    PoreEquilibration(cytosolic=ip3, nuclear=nuclear_ip3).named("l08b_npc_ip3_passage"),
    PoreEquilibration(cytosolic=ip4, nuclear=nuclear_ip4).named("l08b_npc_ip4_return"),
    NuclearThreeKinase(kinase=ipmk, substrate=nuclear_ip3, product=nuclear_ip4, atp=atp_c,
                       adp=adp_c).named("l08b_nuclear_ipmk_three_kinase"),
    # The return leg and the kinase both draw the nuclear IP3, so it
    # carries one policy here, where it is declared.
    Access(pool=nuclear_ip3).named("l08b_nuclear_ip3_access"),
)
start: dict[Stock, Quantity] = {nuclear_ip3: 0 * U, nuclear_ip4: 0 * U}
