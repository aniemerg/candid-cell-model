"""O75128 and Q9BY11. Take COBL to the membrane on a PACSIN1 SH3 site
and nucleate actin there, against the 4R tau cohort that already holds
those sites.

Reconciling the two reported locations: COBL is annotated at the cell
membrane and PACSIN1 in the cytoplasm, and the reported association is
how COBL gets there. COBL's N-terminal proline-rich region carries
several PxxP motifs that bind the SH3 domain of the F-BAR protein
syndapin I, whose F-BAR domain holds the membrane, and syndapin I is
what targets COBL to the membrane in neurons (Schwintzer et al. 2011,
EMBO J 30:3147, rat neurons and purified fragments; the same targeting
is reported in intestinal epithelial cells). So the SH3-bound state
here stands for the membrane-targeted COBL cohort, not a cytosolic
pair.

The site is already spoken for: l01_pacsin1 partitions mobile 4R tau
onto pacsin1_sh3_sites and reads the pairing as keeping that tau off
the microtubule lattice. COBL now competes for the same finite site
pool, so supplying COBL both raises membrane nucleation and releases
4R tau back to the lattice and to its kinases, and raising tau starves
nucleation. That is one site pool read by two mechanisms, which is the
question here.

What it does at the membrane: COBL is an actin nucleator that binds
actin through three WH2 domains, and filament formation needs the
extended L2 linker and, in Ahuja et al. 2007 (Cell 131:337, purified
proteins and neurons), all three WH2 domains, assembling three
monomers in a cross-filament nucleus. Each nucleation therefore moves
three ACTB equivalents from the shared monomer pool into the filament
subunits that l01_arp, destinations and the other polymer routes read,
and the nucleator is retained. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs.contributions.destinations import filament
from runs.contributions.l01_pacsin1 import TauPartition, site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoblCapture(TauPartition):
    source = (
        "Reuse the PACSIN1 partition with COBL in place of tau: one "
        "accessible SH3 site per captured chain, the same borrowed 1 T "
        "unit association and 2 T residence. Assumed: COBL and 4R tau "
        "are interchangeable at a site, with no affinity difference "
        "assigned, and the several PxxP motifs of one COBL occupy one "
        "site rather than cross-linking several syndapin molecules. "
        "Neither simplification is resolved by the record."
    )


class MembraneNucleation(Component):
    source = (
        "Measured form: Ahuja et al. 2007 (Cell 131:337) report three WH2 "
        "domains binding actin, a requirement for all three plus the L2 "
        "linker, and barbed-end growth from a three-monomer cross-filament "
        "nucleus. Contested: Husson et al. 2011, with purified COBL "
        "fragments, found one WH2 domain sufficient for nucleation, so the "
        "three-subunit stoichiometry here is the Ahuja model and is "
        "replaceable with one. Assumed: first order in free ACTB, which "
        "approximates loading of the last limiting WH2 site rather than a "
        "third-order collision, and no separate elongation or capping step, "
        "so the three subunits enter the shared filament pool and are "
        "elongated and recycled by the existing routes. Borrowed: the "
        "0.5/(U T) encounter that l01_arp uses for additions from the same "
        "mobilizable ACTB; its 1/T proportional ceiling on that pool, "
        "declared there, also covers this draw, so no policy is added "
        "here. The nucleator is retained and keeps its site."
    )
    nucleator: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    nucleation = parameter(0.5 / (U * T), nonnegative=True)
    nucleate = cycle(rate=nucleation * nucleator * monomer,
                     per_cycle=[move(3, monomer, polymer)], publish_extent=True)


# Measured: non-dividing primary human hepatocyte half-lives (Mathieson
# et al., PMID 29449567, Data 2 row 6850): COBL 26.253 h (r2 and replicate
# as published) and 25.298 h. Mean on this cell's 10 min per T clock, the
# mapping l03_gfm2 and l12_cdhr2 use. COBL is brain-enriched and the
# measurement is from hepatocytes, so the tissue is borrowed; the record
# reports COBL in intestinal epithelium as well. Applied once, to the free
# pool: the SH3-bound cohort is a state of the same chain and is retired
# only after it returns, which understates total loss and is replaceable.
# No other loss acts on COBL in this cell.
mobile = cell.stock(cytosol, "free_cobl", U)
paired = cell.stock(cytosol, "pacsin1_cobl", U)
parts: tuple[Component, ...] = (
    CoblCapture(site=site, mobile=mobile, paired=paired).named("l01b_cobl_sh3_capture"),
    MembraneNucleation(nucleator=paired, monomer=actb_protein,
                       polymer=filament).named("l01b_cobl_nucleation"),
    Access(pool=mobile).named("l01b_free_cobl_access"),
    synthesis(mobile, 0 * U / T,
              source="Optional neuronal or intestinal COBL pulse, as for the PACSIN1 "
                     "site pool. No measured supply rate, and the hepatocyte tables "
                     "give COBL no copy number."),
    degradation(mobile, 0.693147 / (25.7755 * 6 * T),
                source="PMID 29449567 Data 2 row 6850, COBL 26.253 and 25.298 h in "
                       "non-dividing primary human hepatocytes, mean at 10 min per T; "
                       "see the note above."),
)
# Compare membrane nucleation, filament subunits and PACSIN1-bound 4R tau
# across COBL pulses at a fixed site pool, and repeat with tau withheld.
# Each captured COBL holds one site, and each nucleation moves three ACTB.
start: dict[Stock, Quantity] = {mobile: 0 * U, paired: 0 * U}
