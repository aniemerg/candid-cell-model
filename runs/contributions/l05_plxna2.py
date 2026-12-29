"""O75051 PMID 23104057 mouse Sema3A-PlxnA2-Nrp1 structure.
Assume conserved human 2:2:2 assembly. Match PLXNA1 single-site
units, with two half-complexes per active dimer. Borrow committed
capture at 1/(U² T), and PLXNA1 pairing and Rap turnover scales
from l01_plexin_rap (PMID 22253263). Closed surface cohort.
Compare CRMP2 priming via PLXNA1 and active RAP1B available for
talin recruitment. Retain GDP on Rap with one phosphate released."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l01_sema3a import ligand, nrp1
from runs.contributions.l01_plexin_rap import PlexinRapGap, active, idle, phosphate_c


class PlexinTwoAssembly(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    nrp: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=capture * receptor * nrp * ligand,
                     per_cycle=[move(1, receptor, site), spend(1, nrp), spend(1, ligand)],
                     publish_extent=True)


receptor = cell.stock(cytosol, "surface_plxna2", U)
site = cell.stock(cytosol, "liganded_nrp1_plxna2", U)
dimer = cell.stock(cytosol, "plxna2_signal_dimer", U)
reaction = PlexinTwoAssembly(
    receptor=receptor,
    site=site,
    dimer=dimer,
    nrp=nrp1,
    ligand=ligand,
)
parts: tuple[Component, ...] = (reaction, 
    PlexinRapGap(site=site, enzyme=dimer, loaded=active, spent=idle,
                 pi=phosphate_c).named("plexin_a2_rap_reset"),
)
start: dict[Stock, Quantity] = {
    receptor: 0 * U,
    site: 0 * U,
    dimer: 0 * U,
}
