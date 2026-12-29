"""Continuous amounts of two tracked protein cohorts. Rates and starts are synthetic.
Empty destination pools make no claim about background protein abundance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.expression_inventory import actb_protein, aldh2_precursor, cytosol, matrix
from runs.nuclear_inventory import cell


class Incorporation(Component):
    source = (
        "R03 P60709 rows 323874 (cytosol, TAS), 881903 (actin filament, IBA) "
        "and https://www.uniprot.org/entry/P60709 (G and F forms). "
        "Assume available filament ends and implicit nucleotide supply. "
        "Count incorporated ACTB subunits regardless of filament length."
    )
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    addition = parameter(0.6 / T, nonnegative=True)
    incorporate = flow(
        source=monomer, target=polymer, rate=addition * monomer, publish_total=True,
    )


class Disassembly(Component):
    source = (
        "R03 P55085 row 311775 (IDA, GO:0030836) implicates F2RL1 in positive "
        "regulation of filament depolymerization. Assume a sustained stimulus "
        "activates an abstract cytosolic relay with immediate monomer reuse. "
        "The relay and ACTB specificity are hypotheses. No direct receptor "
        "binding to filaments is implied."
    )
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    stimulus = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    enhancement = parameter(0.8 / (U * T), nonnegative=True)
    activate = flow(source=resting, target=active, rate=stimulus * resting)
    release = flow(
        source=polymer, target=monomer, rate=(basal + enhancement * active) * polymer,
        publish_total=True,
    )


class MatrixImport(Component):
    source = (
        "R03 P05091 row 125350 (TAS, GO:0005759) supports matrix localization. "
        "Pool targeting, transport and maturation as one irreversible transfer "
        "of ALDH2 subunit equivalents. Omit peptide mass and energy costs."
    )
    precursor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    uptake = parameter(0.7 / T, nonnegative=True)
    deliver = flow(source=precursor, target=subunit, rate=uptake * precursor, publish_total=True)


class Tetramerization(Component):
    source = (
        "https://www.rcsb.org/structure/8SHS biological assembly, human ALDH2 "
        "homotetramer. Assume irreversible assembly of a fixed fraction of the "
        "matrix subunit pool per time, without explicit intermediates."
    )
    subunit: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    conversion = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=conversion * subunit * 0.25,
        per_cycle=[spend(4, subunit), form(1, complex_pool)],
        publish_extent=True,
    )


filament = cell.stock(cytosol, "actb_filament_subunits", U)
resting = cell.stock(cytosol, "resting_f2rl1_relay", U)
active = cell.stock(cytosol, "active_f2rl1_relay", U)
subunit = cell.stock(matrix, "aldh2_subunit", U)
tetramer = cell.stock(matrix, "aldh2_tetramer", U)

growth = Incorporation(monomer=actb_protein, polymer=filament)
turnover = Disassembly(resting=resting, active=active, polymer=filament, monomer=actb_protein)
transport = MatrixImport(precursor=aldh2_precursor, subunit=subunit)
assembly = Tetramerization(subunit=subunit, complex_pool=tetramer)

parts: tuple[Component, ...] = (growth, turnover, transport, assembly)
start: dict[Stock, Quantity] = {
    filament: 0 * U, resting: 1 * U, active: 0 * U, subunit: 0 * U, tetramer: 0 * U,
}
