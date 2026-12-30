'Human Complex Portal CPX-26602, complex-9606.tsv line 1927. DOP1A-MON2, golgi-endosome traffic complex. DOP1A Q5JWR5 x2, MON2 Q7Z3U7 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31324769, 38818041.'

# One MON2 homodimer recruits two DOP1A chains. Use the mobile MON2 sites of l11_dop1b as
# single-chain equivalents, with fast exchange between Golgi and recycling endosome sites
# assumed.
# Every MON2 dimer holds two sites out of DOP1B recruitment and WLS sorting. Keep the
# kinesin-dependent cargo specificity and lipid recognition unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Every non-monomer holds two MON2. The partially and fully loaded forms also count one and two
# DOP1A respectively. Only the unoccupied dimer dissociates.
# Assume half-rate association at the remaining vacancy.
# Free DOP1A starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dop1b import mon as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26602, complex-9606.tsv line 1927. DOP1A-MON2, golgi-endosome traffic complex. DOP1A Q5JWR5 x2, MON2 Q7Z3U7 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31324769, 38818041. Assumed slower kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    pairing = parameter(0.8 / (U * T), nonnegative=True)
    splitting = parameter(0.05 / T, nonnegative=True)
    allocate = cycle(rate=pairing * left * left / 2,
                     per_cycle=[spend(2, left), form(1, dimer)], publish_extent=True)
    separate = cycle(rate=splitting * dimer,
                     per_cycle=[spend(1, dimer), form(2, left)])
    on = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    # Two equivalent vacancies at entry, two opportunities to leave at saturation.
    first = cycle(rate=2 * on * dimer * right,
                  per_cycle=[spend(1, dimer), spend(1, right), form(1, single)])
    empty = cycle(rate=off * single,
                  per_cycle=[spend(1, single), form(1, right), form(1, dimer)])
    second = cycle(rate=on / 2 * single * right,
                   per_cycle=[spend(1, single), spend(1, right), form(1, full)],
                   publish_extent=True)
    partial = cycle(rate=2 * off * full,
                    per_cycle=[spend(1, full), form(1, right), form(1, single)])


right = cell.stock(cytosol, "free_dop1a", U)
dimer = cell.stock(cytosol, "cpx_26602_mon2_free_dimer", U)
single = cell.stock(cytosol, "cpx_26602_one_cofactor", U)
full = cell.stock(cytosol, "cpx_26602_two_cofactors", U)
route = Assembly(
    left=left, right=right, dimer=dimer, single=single,
    full=full,
).named("cpx_26602_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=dimer).named("cpx_26602_dimer_access"),
    Access(pool=single).named("cpx_26602_partial_access"),
    Access(pool=right).named("cpx_26602_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    dimer: 0 * U,
    single: 0 * U,
    full: 0 * U,
}


# Select individual genes in expression_sources.DETAILED or HEPATOCYTE. Only selected chains
# replace their nominal U/T supply with shared ribosome initiation and completion. A
# configured locus uses finite Pol II and export. Other messages use effective arrival.
# Original protein starts and free-chain loss are unchanged.
# One completion returns one ribosome and supplies one chain. Any delivery waits use the
# illustrative 1/T translation completion scale. Joint occurrence of the RNA and assembled
# protein in hepatocytes is unresolved.

# Human DOP1A, UniProtKB Q5JWR5, GO:0005829 cytosol (IEA). RefSeq Select NM_015018.4 has a
# matching protein length. Human Protein Atlas ENSG00000083097 reports 22.9 nCPM in
# hepatocytes, a whole-gene RNA weight only.
# Consider a soluble subunit before peripheral recruitment to Golgi or endosomal membranes.
# Assume the newly completed chain is already available in the cytosol. Assume pre-existing
# translatable mRNA.
expression_birth = expression_sources.replace_supply(
    parts, "DOP1A", right, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
