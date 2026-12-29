"""Lamellipodin recruits Mena to available cortical barbed ends.

Q8N8S7, PMID 18158903 supports competing Mena EVH1 ligands.
PMID 26295568 supports lamellipodin clustering of Ena/VASP
and filament tethering. Select ENAH as family representative.
Use one accessible EVH1 recruitment unit on an assembled Mena
cluster per membrane lamellipodin opportunity. No inference about
oligomer stoichiometry or GTPase activation.

Vary testin at fixed RAPH1. Compare vinculin recruitment and CapG
occupancy. Both recruited states retain Mena and lamellipodin.
Growing also holds one end and one terminal ACTB subunit.
Transfer ACTB monomers to the original filament during elongation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fmnl2_end import BarbedGrowth, vacant, filament, actb_protein
from runs.contributions.l12_tes import mena
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClusteredMena(BarbedGrowth):
    source = (
        "Use the recruitment port for an RAPH1 site. Match Mena EVH1 "
        "capture 1/(U T) and 2 T release. Borrow 4 T end residence and "
        "1/(U T) elongation with permissive nucleotide and profilin."
    )


site, recruited, growing = (cell.stock(cytosol, label, U) for label in (
    "membrane_raph1_sites", "raph1_mena", "raph1_mena_terminal_actb",
))
parts: tuple[Component, ...] = (
    Access(pool=recruited).named("raph1_mena_access"),
    ClusteredMena(free=mena, switch=site, recruited=recruited, end=vacant,
                  polymer=filament, growing=growing, monomer=actb_protein),
)
start: dict[Stock, Quantity] = {site: 0 * U, recruited: 0 * U, growing: 0 * U}
