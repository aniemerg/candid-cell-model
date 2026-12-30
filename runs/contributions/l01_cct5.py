"""A finite CCT5 supply can expand the shared TRiC folding capacity.

At equal late-subunit input and ACTB and tubulin demand, compare CCT
occupancy and l12_tubulin_cct hydrolysis with and without extra CCT5.
Each completed double ring yields two modeled client slots. Count one
CCT5 per slot, including all occupied states. For this pulse supply
ADP-preloaded subunits, eight ADP equivalents per assembled slot, and
leave nucleotide exchange and ATP hydrolysis on the existing clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l02_folding import cct
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChaperoninAssembly(Component):
    source = (
        "P48643. PMID 37625406 supports early CCT2/4/5/7 association "
        "and labile late subunits. Use matched input sets for CCT2/4/7. "
        "P17987 is TCP1 (CCT1). Assume CCT8 joins before "
        "TCP1 and CCT3/6, without requiring this unique order in cells. "
        "Count individual ring equivalents during concurrent assembly "
        "and pair only for release as usable slots. Assume comparable "
        "1 T assembly stages at unit partners, no allosteric coupling, "
        "stable completed complexes and 2/T precursor access limits."
    )
    five: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    tcp1: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    missing_three: Stock = reads_amount(U)
    missing_six: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    five_access = share(five, capacity=ceiling * five, grant=proportional)
    incomplete = share(joined, capacity=ceiling * joined, grant=proportional)
    three_access = share(three, capacity=ceiling * three, grant=proportional)
    six_access = share(six, capacity=ceiling * six, grant=proportional)
    tcp1_access = share(tcp1, capacity=ceiling * tcp1, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    closure = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    stabilize = cycle(rate=capture * five * early,
                      per_cycle=[spend(1, five), move(1, early, core)])
    extend = cycle(rate=capture * core * eight,
                   per_cycle=[spend(1, eight), move(1, core, extended)])
    recruit = cycle(rate=capture * extended * tcp1,
                    per_cycle=[spend(1, tcp1), move(1, extended, joined)], publish_extent=True)
    # P40227. Assume CCT6A for the somatic cohort, with either order
    # of the last two additions and equal encounter rates.
    add_three = cycle(rate=capture * joined * three,
                      per_cycle=[spend(1, three), move(1, joined, missing_six)])
    add_six = cycle(rate=capture * joined * six,
                    per_cycle=[spend(1, six), move(1, joined, missing_three)])
    close_three = cycle(rate=closure * missing_three * three,
                        per_cycle=[spend(1, three), move(1, missing_three, ring)])
    close_six = cycle(rate=closure * missing_six * six,
                      per_cycle=[spend(1, six), move(1, missing_six, ring)])
    pair = cycle(rate=pairing * ring * ring / 2,
                 per_cycle=[move(2, ring, slots)], publish_extent=True)


five, early, core, ring = (
    cell.stock(cytosol, name, U) for name in (
        "free_cct5", "cct2_4_7_sets", "cct2_4_5_7_intermediate",
        "complete_cct_ring",
    )
)
# Compare tubulin transfer at equal CCT8 and declining TCP1 supply.
# Include both incomplete states in TCP1 totals. At fixed CCT3 input
# limiting CCT6A can leave CCT3 in an open ring.
three = cell.stock(cytosol, "available_cct3", U)
six = cell.stock(cytosol, "available_cct6a", U)
missing_three = cell.stock(cytosol, "cct_lacking_cct3", U)
missing_six = cell.stock(cytosol, "cct_lacking_cct6a", U)
eight = cell.stock(cytosol, "available_cct8", U)
extended = cell.stock(cytosol, "cct2_4_5_7_8", U)
tcp1 = cell.stock(cytosol, "available_tcp1", U)
joined = cell.stock(cytosol, "tcp1_cct2_4_5_7_8", U)
route = ChaperoninAssembly(five=five, early=early, core=core, eight=eight, extended=extended,
                           tcp1=tcp1, joined=joined, three=three, six=six, missing_three=missing_three,
                           missing_six=missing_six, ring=ring, slots=cct)
parts: tuple[Component, ...] = (
    route,
    synthesis(five, 0 * U / T, source="Optional CCT5 input pulse."),
    degradation(five, 0.05 / T, source="Assume free CCT5 persists for 20 T on average."),
    *(part for subunit in (tcp1, three, six) for part in (
        synthesis(subunit, 0 * U / T, source="Optional late subunit pulse as for CCT5."),
        degradation(subunit, 0.5 / T, source="Assume labile free chains last 2 T on average."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, early, core, eight, extended, tcp1, joined, three, six, missing_three, missing_six, ring)}


# CCT5 (UniProt P48643, RHEA:13065) supplies the cytosol pool read by ChaperoninAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CCT5", five, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# CCT3 (UniProt P49368, RHEA:13065) supplies the cytosol pool read by ChaperoninAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_cct3 = measured_lifetime("CCT3", three)
parts = life_cct3.renew(parts)
start.update(life_cct3.start)
expression_birth_cct3 = expression_sources.replace_supply(
    parts, "CCT3", life_cct3.arrival, route="rapid", existing_message=True,
)
parts = expression_birth_cct3.parts
start.update(expression_birth_cct3.start)


# CCT6A (UniProt P40227, RHEA:13065) supplies the cytosol pool read by ChaperoninAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
life_cct6a = measured_lifetime("CCT6A", six)
parts = life_cct6a.renew(parts)
start.update(life_cct6a.start)
expression_birth_cct6a = expression_sources.replace_supply(
    parts, "CCT6A", life_cct6a.arrival, route="folding", existing_message=True,
)
parts = expression_birth_cct6a.parts
start.update(expression_birth_cct6a.start)


# TCP1 (UniProt P17987, RHEA:13065) supplies the cytosol pool read by ChaperoninAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
life_tcp1 = measured_lifetime("TCP1", tcp1)
parts = life_tcp1.renew(parts)
start.update(life_tcp1.start)
expression_birth_tcp1 = expression_sources.replace_supply(
    parts, "TCP1", life_tcp1.arrival, route="folding", existing_message=True,
)
parts = expression_birth_tcp1.parts
start.update(expression_birth_tcp1.start)
