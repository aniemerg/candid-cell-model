"""At equal intact HSD17B4 vary TYSND1 and follow hydroxyacyl
intermediate and ACAA1 supply. Count one hydratase and one
dehydrogenase equivalent per full-length chain, including the held
substrate. After processing count each released domain separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l01_hsd17b4 as dbp
from runs.contributions.l06_tysnd1 import MatrixProcessing, active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DomainSeparation(MatrixProcessing):
    source = (
        "R-HSA-9033530 PMID 22002062. Interpret incoming bifunctional "
        "enzyme as full length. Borrow ACAA1 encounter and processing "
        "times. The two products here are retained catalytic domains, "
        "N-terminal dehydrogenase and hydratase with SCP2-like region."
    )


class SeparatedActivities(Component):
    source = (
        "P51659 RHEA:26526 and RHEA:32711. Assume activity conserved "
        "per released domain after rapid assembly, interrupted while held "
        "by TYSND1. Borrow intact kinetics and the same NAD pool."
    )
    hydratase: Stock = reads_amount(U)
    dehydrogenase: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # HSD17B4 P51659, human apparent Km 13 uM for NAD, PMID 9089413.
    # Assume 1000 micromolar per U for nad_plus. Retain the original low-substrate slope.
    apparent_hsd17b4_nad = parameter(0.013 * U, within=(1e-8, 100000))
    hydrate = flow(source=enoyl, target=hydroxy,
                   rate=dbp.route.hydration * hydratase * enoyl, publish_total=True)
    oxidize = cycle(rate=(dbp.route.oxidation * dehydrogenase * hydroxy * nad)
                 * apparent_hsd17b4_nad / (apparent_hsd17b4_nad + nad),
                    per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True)


held, dh, hyd = (cell.stock(dbp.peroxisome, name, U) for name in (
    "tysnd1_hsd17b4", "hsd17b4_dehydrogenase", "hsd17b4_hydratase_scp2l",
))
parts: tuple[Component, ...] = (
    DomainSeparation(enzyme=active, precursor=dbp.active, held=held, mature=dh, peptide=hyd),
    SeparatedActivities(hydratase=hyd, dehydrogenase=dh, enoyl=dbp.enoyl, hydroxy=dbp.hydroxy,
                        keto=dbp.keto, nad=dbp.nad, nadh=dbp.nadh),
    Access(pool=dbp.active).named("full_length_hsd17b4_access"),
    Access(pool=dbp.hydroxy).named("peroxisomal_hydroxyacyl_access"),
    *(degradation(s, 0.05 / T, source="Retain 20 T HSD17B4 lifetime per released domain.")
      for s in (dh, hyd)),
)
start: dict[Stock, Quantity] = {held: 0 * U, dh: 0 * U, hyd: 0 * U}
