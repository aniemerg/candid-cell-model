"""Extracellular full-length CPE partitions surface WNT3A complexes.

P16870. PMID 22824791 reports association of full-length CPE with
WNT3A and Frizzled and reduced canonical signaling. Use the existing
engaged cohort as an accessible receptor subset. Assume LRP6 remains
associated and scaffold priming waits for CPE release. Supply only
secreted full-length CPE, distinct from intragranular enzyme and
the N-terminally truncated splice form. No proteolysis assigned.

At matched WNT3A secretion vary extracellular CPE and compare
CAPRIN2 docking and receptor withdrawal. The held state retains one
CPE and one preexisting WNT3A–Frizzled–LRP6 opportunity, including
the ligand's acyl group. No new ligand captured from free solution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l03_lgr6 import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Copartition(TransContact):
    source = "Assume 1/(U T) local encounter and 2 T residence over the priming pulse."


free = cell.stock(cytosol, "extracellular_full_length_cpe", U)
held = cell.stock(cytosol, "cpe_wnt3a_fzd_lrp6", U)
parts: tuple[Component, ...] = (Copartition(receptor=engaged, sites=free, occupied=held),)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
