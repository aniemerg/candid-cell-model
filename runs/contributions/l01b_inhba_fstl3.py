"""UPB-O95633-P08476. FSTL3 wraps mature activin A away from ActRIIA.

PMID 18768470 (Stamler et al. 2008, J Biol Chem; 2.5 angstrom crystal
structure): two FSTL3 surround one activin A dimer and together cover
all of its receptor sites. PMID 16627583 (Sidis et al. 2006,
Endocrinology; binding and cell assays): FSTL3 and the follistatin
isoforms bind activin with similar affinity and kinetics, and FSTL3
does not associate with the cell surface. The queue record PMID
11279126 maps the follistatin N-terminal domain needed for activin
binding and neutralization.

Add secreted FSTL3 as a second carrier for the existing extracellular
activin A (l02_activin_a ligand), next to FST288 (l06_fst288). Wrapped
activin cannot be captured by the shared ACVR2A pair, so less ALK4 is
recruited and less SMAD2 is marked, and ACVR2A stays free for the BMP
routes. FSTL3 and FST288 compete for the same free dimer. Capture
destroys neither partner. The first FSTL3 can leave, and the 2:1
complex is treated as stable for this short pulse.

Not resolved: FSTL3 binding of myostatin, which the same study
reports, and the difference in surface retention between FSTL3 and
FST288, since neither carrier has a surface-bound state here.
Supplied as an optional extracellular pulse with no supply or loss,
as FST288 is. Count one FSTL3 in the half complex and two in the
wrapped one, each with one activin A dimer of two beta-A chains.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_activin_a import ligand as activin
from runs.contributions.l06_fst288 import FollistatinCapture
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fstl3Capture(FollistatinCapture):
    source = (
        "PMID 18768470 for 2:1 and full receptor-site coverage. PMID "
        "16627583 found activin binding kinetics similar to follistatin, "
        "so keep the l06_fst288 values: 1/(U T) per binding step and "
        "0.5/T escape of the first FSTL3. Those values are illustrative "
        "and were not converted from the measured constants."
    )


free = cell.stock(cytosol, "external_fstl3", U)
half = cell.stock(cytosol, "activin_a_one_fstl3", U)
wrapped = cell.stock(cytosol, "activin_a_two_fstl3", U)
parts: tuple[Component, ...] = (
    Fstl3Capture(antagonist=free, dimer=activin, half=half,
                 wrapped=wrapped).named("l01b_inhba_fstl3_capture"),
    Access(pool=free).named("l01b_external_fstl3_access"),
    Access(pool=half).named("l01b_activin_a_one_fstl3_access"),
)
# Compare SMAD2 marking and free ACVR2A across FSTL3 pulses at matched
# activin A, with and without FST288. Implemented and parse-checked only.
start: dict[Stock, Quantity] = {free: 0 * U, half: 0 * U, wrapped: 0 * U}
