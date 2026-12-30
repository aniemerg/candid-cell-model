"""Q14376 GO:0003978 and UniProt Q14376. Human GALE interconverts
UDP hexoses, recycling bound NAD internally. Omit N-acetyl substrates.
P78381 (PMIDs 12682060, 9010752) supports SLC35A2 exchange with UMP.
Trace only the inward arm under initial donor loading. Count one
lumen UMP per export, no implicit regeneration from transferase UDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l02_dolichol import ump
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l10_glycogen import udp_glucose
from runs.contributions.l12_lactose import gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DonorExchange(Component):
    source = (
        "Use symmetric unit dilute GALE rates as a neutral sensitivity "
        "baseline, no measured equilibrium inference. Match exchange to "
        "epimerization at unit inputs and allow both UDP-Gal requests."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    forward = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(galactose, capacity=ceiling * galactose, grant=proportional)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # Apply identical attenuation to the two directions of a reversible step.
    # GALE Q14376, human apparent Km 69 uM for UDP-galactose, PMID 11117433, 16302980.
    # Assume 100 micromolar per U for udp_galactose. Retain the original low-substrate slope.
    apparent_gale_galactose = parameter(0.69 * U, within=(1e-8, 100000))
    make = flow(source=glucose, target=galactose, rate=(forward * enzyme * glucose)
                 * apparent_gale_galactose / (apparent_gale_galactose + galactose))
    restore = flow(source=galactose, target=glucose, rate=(reverse * enzyme * galactose)
                 * apparent_gale_galactose / (apparent_gale_galactose + galactose))
    transport = cycle(
        rate=exchange * carrier * galactose * counter,
        per_cycle=[spend(1, galactose), spend(1, counter), form(1, lumen), form(1, exported)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_gale", U)
carrier = golgi_stock("active_slc35a2")
galactose = cell.stock(cytosol, "udp_galactose", U)
counter = golgi_stock("ump")
route = DonorExchange(enzyme=enzyme, carrier=carrier, glucose=udp_glucose, galactose=galactose,
                      lumen=gal, counter=counter, exported=ump)
# The UDP-GalNAc leg in l08b_slc35a2_galnac displaces the same lumenal
# UMP as the UDP-Gal arm above. DirectGolgiExchange in l01_slc35d4
# already shares this counter-substrate.
parts: tuple[Component, ...] = (route, *(
    part for protein in (enzyme, carrier) for part in (
        synthesis(protein, 0.05 * U / T, source="Balance an assumed unit active pool."),
        degradation(protein, 0.05 / T, source="Choose 20 T turnover, slow vs exchange."),
    )
))
# With Golgi UDP-Gal depleted compare unit UDP-glucose pulses with
# 0 vs 1 U lumen UMP. Each delivered donor permits one galactose
# transfer and displaces one UMP. Include glycogen in hexose recovery.
start: dict[Stock, Quantity] = {enzyme: 1 * U, carrier: 1 * U, galactose: 0 * U, counter: 0 * U}


# Human GALE, UniProtKB 2026_04 Q14376. Delay cytosolic competence by one effective folding
# step.
# UniProtKB Q14376, RHEA:22168, reviewed subunit annotation, PMID 10801319, PMID 16302980.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
gale_assembly, expression_birth = assemble_supply(
    parts, "GALE", enzyme, cytosol, ((1, 1, 2),),
    route="folding", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="GALE precursor loss is illustrative. UniProtKB Q14376 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
