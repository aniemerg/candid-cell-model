"""RH-78543. CARS2 also makes cysteine persulfide from two cysteines.

UniProtKB 2026_04 lists RHEA:78543 for CARS2 Q9HA77 in mitochondria:
two L-cysteine give S-sulfanyl-L-cysteine and L-alanine (PMID 29079736,
the study that also establishes its aminoacylation). l03_cars2 charges
tRNA-Cys with the shared matrix cysteine and says what it leaves out:
"excluding persulfide chemistry". This is that reaction.

Here the same active CARS2 of l03_cars2 takes two cysteines from the
pool that NFS1 and iron-sulfur assembly draw on, releasing one alanine
into the pool that NFS1 and the transaminases share and leaving a
cysteine persulfide. The sulfane sulfur then passes to the matrix
sulfide pool of l01_sqor, returning the cysteine, so SQOR can oxidize
it with glutathione and pass two electrons to ubiquinone.

RH-78627. The same entry lists the next step, RHEA:78627: the
persulfide plus another cysteine give S-disulfanyl-L-cysteine and a
second alanine. That chain extension is here too, with the same enzyme,
and the polysulfide gives up a sulfane sulfur by the same release,
returning to the persulfide. So the catalytic cycle can take two or
three cysteines per sulfur delivered, and a cysteine-rich matrix holds
more of the sulfur on the carrier before SQOR sees it.

Another component sees three things. Cysteine spent this way is
cysteine not charged onto tRNA-Cys here, not desulfurated by NFS1 for
clusters and tRNA thiolation, and not available to the cluster
machinery of l01_niaufx. Sulfide reaching SQOR adds quinol beside
complex I, complex II and ETFDH, so this is a path from cysteine to
the respiratory chain. And the alanine joins the pool that GPT2, AGXT2
and AARS2 use.

Rates. The Rhea entry and PMID 29079736 establish the reaction, not a
constant in these units. Assumed: 0.1/(U U T) at unit enzyme and two
cysteines, the dilute charging coefficient scale of l03_cars2, so the
two activities of one enzyme stand on the same footing at unit pools;
and 1/T release of the sulfane sulfur, with the reductant buffered as
l03_nfs1 buffers its relay. The persulfide is one lumped species: no
protein-bound intermediate, no transfer to a specific acceptor and no
direct hydrogen sulfide formation is claimed. Sulfur and carbon
balance: of two cysteines, one leaves as alanine and one returns to
the pool after its added sulfur goes to sulfide. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import ala, cys
from runs.contributions.l01_sqor import sulfide
from runs.contributions.l03_cars2 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PersulfideSynthesis(Component):
    source = (
        "RHEA:78543 through UniProt Q9HA77 with PMID 29079736; no rate "
        "taken from either. Assumed 0.1/(U U T) at unit enzyme and "
        "cysteine, matching the dilute charging coefficient this enzyme "
        "uses in l03_cars2, and 1/T release of the sulfane sulfur to "
        "the matrix sulfide pool with the reducing equivalent buffered, "
        "as in the l03_nfs1 relay. Two cysteines per event, one of them "
        "returned on release. The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    persulfide: Stock = reads_amount(U)
    polysulfide: Stock = reads_amount(U)
    sulfide: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    form_persulfide = cycle(
        rate=activity * enzyme * amino * amino,
        per_cycle=[spend(2, amino), form(1, alanine), form(1, persulfide)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=release * persulfide,
        per_cycle=[spend(1, persulfide), form(1, amino), form(1, sulfide)],
        publish_extent=True,
    )
    # RHEA:78627, the chain extension of the same entry: the persulfide
    # and one more cysteine give the disulfanyl form and one alanine.
    # Assumed to run at the same coefficient as the first condensation,
    # which the entry does not resolve.
    extend = cycle(
        rate=activity * enzyme * persulfide * amino,
        per_cycle=[spend(1, amino), spend(1, persulfide), form(1, alanine),
                   form(1, polysulfide)],
        publish_extent=True,
    )
    shorten = cycle(
        rate=release * polysulfide,
        per_cycle=[spend(1, polysulfide), form(1, persulfide), form(1, sulfide)],
        publish_extent=True,
    )


persulfide = cell.stock(matrix, "cysteine_persulfide", U)
polysulfide = cell.stock(matrix, "s_disulfanyl_cysteine", U)
parts: tuple[Component, ...] = (
    PersulfideSynthesis(enzyme=active, amino=cys, alanine=ala, persulfide=persulfide,
                        polysulfide=polysulfide,
                        sulfide=sulfide).named("l03b_cars2_persulfide_synthesis"),
    Access(pool=persulfide).named("l03b_cysteine_persulfide_access"),
    Access(pool=polysulfide).named("l03b_disulfanyl_cysteine_access"),
)
# Cysteine, alanine, sulfide and the enzyme keep their owners' policies
# in l01_niaufx, l01_sqor and l03_cars2. Illustrative: at fixed cysteine
# compare charged tRNA-Cys, new clusters and SQOR quinol with this
# activity at its assumed rate and at zero, and raise cysteine to see
# the sulfur held as the disulfanyl form before release.
start: dict[Stock, Quantity] = {persulfide: 0 * U, polysulfide: 0 * U}
