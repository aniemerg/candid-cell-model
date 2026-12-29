"""Nuclear snRNA delivery to two competing SMN clients.

R-HSA-191825 and PMID 11333016 support PHAX on CBC-bound capped
snRNAs. Treat supplied capped U1 and compact U2 precursors as competent
for export. U6 excluded. Assume one CBC and one PHAX per cargo, with
PHAX supplied in its phosphorylated state. Borrow the RanBP2 stripping route from
l08_cby1, returning one XPO1:Ran-GTP to that module for hydrolysis
and receptor recovery. Fold CBC reimport into release.
Include both cargo states in CBC, PHAX and snRNA totals and each arrived
state in Ran and XPO1 totals. U1 goes directly to SMN, U2 to DDX20.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_smn as smn, l04_ddx20 as opening, l08_cby1 as pore, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SnRNAExport(Component):
    source = (
        "R-HSA-191825. Assume concerted 1 T cap complex formation at "
        "unit partners. Borrow Chibby transit and stripping rates."
    )
    rna: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    phax: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(
        rate=assembly * rna * cbc * phax,
        per_cycle=[spend(1, rna), spend(1, cbc), spend(1, phax), form(1, bound)],
    )
    transit = cycle(
        rate=pore.route.transit * bound * receptor * ran,
        per_cycle=[move(1, bound, arrived), spend(1, receptor), spend(1, ran)],
    )
    release = cycle(
        rate=pore.route.stripping * ranbp2 * arrived,
        per_cycle=[spend(1, arrived), form(1, stripped), form(1, cbc),
                   form(1, discharged), form(1, delivered)], publish_extent=True,
    )


discharged = cell.stock(cytosol, "discharged_phospho_phax", U)
phax = cell.stock(nucleus, "available_phax", U)
u1 = cell.stock(nucleus, "capped_u1_precursor", U)
u2 = cell.stock(nucleus, "capped_compact_u2_precursor", U)
u1_bound = cell.stock(nucleus, "cbc_phax_u1", U)
u2_bound = cell.stock(nucleus, "cbc_phax_u2", U)
u1_arrived = cell.stock(cytosol, "xpo1_ran_cbc_phax_u1", U)
u2_arrived = cell.stock(cytosol, "xpo1_ran_cbc_phax_u2", U)
parts: tuple[Component, ...] = (
    Access(pool=phax).named("phax_access"),
    Access(pool=pore.xpo1).named("xpo1_access"),
    *(SnRNAExport(rna=rna, cbc=cap.free, phax=phax, discharged=discharged, bound=bound, receptor=pore.xpo1,
                  ran=pore.ran_gtp, arrived=arrived, ranbp2=pore.ranbp2,
                  stripped=pore.stripped, delivered=delivered).named(name)
      for name, rna, bound, arrived, delivered in (
          ("phax_u1", u1, u1_bound, u1_arrived, smn.rna),
          ("phax_u2", u2, u2_bound, u2_arrived, opening.compact),
      )),
)
start: dict[Stock, Quantity] = {
    discharged: 0 * U, phax: 1 * U, u1: 0 * U, u2: 0 * U, u1_bound: 0 * U, u2_bound: 0 * U,
    u1_arrived: 0 * U, u2_arrived: 0 * U,
}


# Q9H814. PMCID PMC2223276 supports cytosolic PP2A-B and nuclear
# CK2. doi:10.1038/s41594-025-01595-5 detects four ST2 phosphoserines
# in a peptide assay. Track this cluster only, assuming full occupancy.
# Couple dephosphorylation to rapid reimport and count four phosphates
# per competent PHAX, bound, arrived and discharged. Compare 0.1 and
# 1 U CK2 at matched U1 and U2 pulses for sustained SMN substrate.
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.protein_turnover import degradation, synthesis


class PhaxRecovery(Component):
    source = (
        "Assume 1 T resetting and 1 T activation at unit partners. "
        "Rapid nuclear ATP exchange and buffered magnesium and water. "
        "Lump sequential transfers into the first ATP-dependent encounter."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(1 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(rate=reset * phosphatase * discharged,
                    per_cycle=[move(1, discharged, returned), form(4, pi)])
    reactivate = cycle(rate=activation * kinase * returned * atp,
                       per_cycle=[move(1, returned, active), move(4, atp, adp)], publish_extent=True)


returned = cell.stock(nucleus, "dephosphorylated_phax", U)
ck2 = cell.stock(nucleus, "soluble_ck2_holoenzyme", U)
pp2a = cell.stock(cytosol, "soluble_pp2a_b55", U)
parts += (
    PhaxRecovery(kinase=ck2, phosphatase=pp2a, discharged=discharged,
                 returned=returned, active=phax, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(part for enzyme in (ck2, pp2a) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced soluble holoenzyme assembly."),
        degradation(enzyme, 0.1 / T, source="Borrow Integrator active lifetime of 10 T."),
    )),
)
start.update({returned: 0 * U, ck2: 1 * U, pp2a: 1 * U})
