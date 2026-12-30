"""Two HIP1R chains make the mobile dimer the pit recruits.

R-HSA-8868221 (Reactome human release 99) is the cytosolic HIP1R dimer,
O75146. The multiplicity it names, two HIP1R per dimer, is what this module
resolves; HIP1R dimerizes through its coiled coil, which is the region
between its clathrin light-chain and F-actin contacts.

Which process needs the assembled form. Two, and both already count the
dimeric linker. l01_hip1r_clta recruits one mobile HIP1R per complete CLTA
triskelion into the pit, on the clathrin light-chain dependence it cites,
and l12_hip1r then pairs the pit-available HIP1R with cortactin to cap a
barbed end. The entry point of that chain, mobile_hip1r, starts at 0 U and
nothing ever produced it, so the route could not run: the recruitment and
the capping both waited on a pool with no source. This module gives it one,
from a chain cohort, with the dimerization explicit.

What this changes. Mobile HIP1R now follows the square of the chain cohort,
so halving the chains at equal total protein cuts the linker fourfold, and
the pit recruitment that consumes one complete CLTA triskelion per deposited
unit becomes a function of chain supply rather than of a pool that was set
directly. Downstream, cortactin and the barbed end see the same change, and
the triskelion that recruitment consumes is the one l11_clta builds and
l11_mixed_triskelion can now finish with either light chain, so the actin
and the coat arms of this cell meet at that step.

Counts. Two chains per dimer, counted in the HIP1R balance together with
the mobile dimer, the pit-available pool, the cortactin pair and the capped
barbed end. The mobile pool keeps its declaration and start with its owner
in l01_hip1r_clta; the chain and its loss are owned here. A chain inside a
dimer is not counted again as a chain.

Default cell unchanged. The chain cohort rests at 0 U with an optional
supply, so mobile HIP1R stays at 0 unless a run supplies chains, exactly as
before this change.

Suggested comparison, not run here: supply chains and follow mobile HIP1R,
deposited pit units, free CLTA triskelia, the cortactin pair and capped
barbed ends, then halve the cohort for the square dependence.

Values. Measured: the two-subunit composition of the state. No
dimerization rate, chain abundance or chain half-life for HIP1R was found,
and the packet carries none. Borrowed: 0.25/(U T) pairing on the square of
the chain pool, the form and value l11_znt4 uses for its own homodimer, an
initial subunit depletion time of one T for a 2 U pulse, as in
l11_znt3_homodimer, l11_uso1_dimer and l11_kif18a_dimer; a 20 T chain
lifetime, the free-protein scale this cell borrows for cortical and coat
proteins of this class. Assumed: irreversible pairing with no subunit
exchange, as this cell assumes for its other oligomers; no lipid, clathrin
or actin requirement for dimerization itself, the contacts being on either
side of the coiled coil; the dimer is the only recruitment-competent form,
which is what both users already assume by counting one HIP1R per unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_hip1r_clta import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LinkerDimerization(Component):
    source = (
        "R-HSA-8868221, two HIP1R per dimer, joined through the coiled "
        "coil. Borrow the l11_znt4 homodimer form and rate, 0.25/(U T) on "
        "the square of the chain pool, an initial depletion time of one T "
        "for a 2 U pulse. Irreversible, with only the dimer competent for "
        "recruitment, which is how l01_hip1r_clta and l12_hip1r count it."
    )
    subunits: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=pairing * subunits * subunits,
        per_cycle=[spend(2, subunits), form(1, dimer)],
        publish_extent=True,
    )


chain = cell.stock(cytosol, "free_hip1r_chain", U)
parts: tuple[Component, ...] = (
    LinkerDimerization(subunits=chain, dimer=mobile).named("l11_hip1r_dimerization"),
    synthesis(chain, 0 * U / T, source="Optional HIP1R chain cohort; the only source of mobile HIP1R."),
    degradation(chain, 0.05 / T,
                source="Assume a 20 T free lifetime, the scale this cell borrows for free "
                       "cortical and coat proteins; no HIP1R measurement was found."),
)
start: dict[Stock, Quantity] = {chain: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_hip1r = measured_lifetime("HIP1R", chain)
parts = life_hip1r.renew(parts)
start.update(life_hip1r.start)

parts = (*parts, *shared_draws(chain))
