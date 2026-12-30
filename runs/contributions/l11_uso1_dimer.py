"""Two USO1 monomers make the p115 dimer that the tethers are counted in.

R-HSA-5694302 (Reactome human release 99) is the cytosolic USO1 homodimer,
in COPII-mediated vesicle transport. Its references PMID 19164740, 25406594,
22013193, 9647643 and 19758564 come from the packet and are read as data.
The multiplicity it names, two USO1 per dimer, is what this module resolves.

Which process needs the assembled form. Three, and all of them already
count the dimer rather than the chain. l01_uso1 docks one p115 dimer on
each accessible Rab1B-GTP and uses the bound tether to add a Q-set
assembly increment with BET1 and STX5:GOSR2. l11_proctsc_tether spends one
dimer, with one Golgi matrix pair, to dock proCTSC carriers. l11_scfd1_qset
holds it in the early Rab1B:USO1:SCFD1 Q-set. None of them could run from
monomers, because free_uso1_dimer arrived as an assembled pool: its only
supply in l01_uso1 is an optional assembled p115 input, which absorbs the
dimerization. That is the step added here.

What this changes. The dimer pool now responds to the monomer cohort
instead of being set directly, and two monomers are spent per dimer, so a
run that supplies monomers and leaves the assembled input at 0 gets the
same tethering with an explicit subunit cost. Nothing else in the cell
reads USO1 monomers, so the competition stays downstream of the dimer,
where the three uses above draw on it under the single policy l01_uso1
publishes with that stock.

Counts. Two monomers per dimer, counted in the USO1 balance together with
the dimer, the Rab1B-bound tether and the Q-set and docking states that
hold it. The dimer keeps its own loss in l01_uso1; the monomer's is owned
here.

Default cell unchanged. The monomer cohort rests at 0 U with an optional
supply, as the assembled input in l01_uso1 does, so no tether appears that
was not supplied.

Suggested comparison, not run here: supply monomers instead of assembled
dimer at matched total USO1 and follow free dimer, Rab1B-bound tether,
Q-set assembly and proCTSC docking, then halve the monomer cohort to see
the square dependence the pairing gives.

Values. Measured: the two-subunit composition of R-HSA-5694302, and
hepatocyte USO1 half-lives of 96.691 and 99.488 h in two replicates
(PMID 29449567 Data 2), a whole-cell gene-level value covering mostly
assembled protein, with no mapping to T; l01_uso1 already assumes a 20 T
free lifetime for the dimer and that is left alone. Borrowed: 0.25/(U T)
pairing on the square of the monomer pool, the form and value l11_znt4 uses
for its own homodimer, an initial subunit depletion time of one T for a
2 U pulse, also used in l11_znt3_homodimer; a 10 T monomer lifetime, half
the dimer's, the orphan-subunit convention of l11_cdc50b. Assumed:
irreversible pairing with no exchange of subunits, as this cell assumes for
its other oligomers; no chaperone, nucleotide or modification requirement
for dimerization, none being reported in what was read here; the dimer is
the only competent form, which is what the three uses above already assume
by counting dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_uso1 import tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TetherDimerization(Component):
    source = (
        "R-HSA-5694302, two USO1 per dimer. Borrow the l11_znt4 homodimer "
        "form and rate, 0.25/(U T) on the square of the subunit pool, an "
        "initial depletion time of one T for a 2 U pulse. Irreversible, "
        "with only the dimer competent, which is how l01_uso1, "
        "l11_proctsc_tether and l11_scfd1_qset already count it. No "
        "cofactor or modification requirement is reported."
    )
    subunits: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=pairing * subunits * subunits,
        per_cycle=[spend(2, subunits), form(1, dimer)],
        publish_extent=True,
    )


monomer = cell.stock(cytosol, "free_uso1_monomer", U)
parts: tuple[Component, ...] = (
    TetherDimerization(subunits=monomer, dimer=tether).named("l11_uso1_dimerization"),
    synthesis(monomer, 0 * U / T,
              source="Optional USO1 monomer cohort; leave the assembled p115 input of "
                     "l01_uso1 at 0 when using this route, so the chain is not counted twice."),
    degradation(monomer, 0.1 / T,
                source="Assume a 10 T monomer lifetime, half the dimer's 20 T in l01_uso1, "
                       "following the orphan-subunit convention of l11_cdc50b."),
)
start: dict[Stock, Quantity] = {monomer: 0 * U}

parts = (*parts, *shared_draws(monomer))
