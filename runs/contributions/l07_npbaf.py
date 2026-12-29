"""A progenitor BAF assembly route shares the free SMARCA2 pool.

O96019 GO:0071564 IDA 96140 supports ACTL6A membership. Yoo et al.
PMC2921580 describe the developmental exchange of BAF53a and BAF45a for
neuronal paralogs in mouse neural development. Represent a residual
progenitor cohort during a transition, without inferring a switch time.
One PHF10-containing complement, ACTL6A and SMARCA2 per functional set
are assumed. This selected BRM route excludes alternative ATPases.

For a transition supply 0.5 U each of free ACTL6A and PHF10 sets alongside
the optional neuronal inputs. No new SMARCA2 enters with this pulse.
Keep both added structural cohorts closed. Existing GBAF-specific subunits
are already committed and are outside this free ACTL6A allocation.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_nbaf as neuronal
from runs.contributions.l07_pbaf import smarca2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ProgenitorAssembly(neuronal.NeuronalAssembly):
    source = "O96019 IDA 96140. Match the neuronal exchange rates to isolate partner availability."


class ProgenitorOpening(neuronal.NeuronalOpening):
    source = "Assume the same net opening rate and ATP cost as nBAF, without locus specificity."


actl6a = cell.stock(nucleus, "free_actl6a", U)
# A free PHF10 can enter esBAF. The complete progenitor complement
# cannot donate this subunit without first releasing its scaffold.
free_phf10 = cell.stock(nucleus, "free_phf10", U)
phf10 = cell.stock(nucleus, "phf10_progenitor_sets", U)
npbaf = cell.stock(nucleus, "progenitor_smarca2_baf", U)
start: dict[Stock, Quantity] = {free_phf10: 0 * U, actl6a: 0 * U, phf10: 0 * U, npbaf: 0 * U}
assembly = ProgenitorAssembly(complement=phf10, actin_like=actl6a, motor=smarca2, assembled=npbaf)
opening = ProgenitorOpening(
    enzyme=npbaf, closed=ac.closed, opened=ac.opened, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (assembly, opening)
