"""R-HSA-1592235. PMID 19951946 supports human GABP regulation
of POLG2 but not POLG. Keep catalytic subunit input independent.
PDB 2G4C and 3IKM support an accessory dimer per holoenzyme.
Count one illustrative cytidine addition on an eligible matrix
DNA end. No genome copying or processivity inference.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_mterf1 import TerminationExpression
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PolymeraseAssembly(Component):
    source = (
        "Assume pair formation at one monomer U/T consumed at unit "
        "input, one T catalytic subunit recruitment and dilute addition "
        "at the POLRMT scale. Count holoenzyme-dependent output only. "
        "Buffer Mg. Preserve unincorporated nucleotide separately."
    )
    subunit: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    pair_up = cycle(rate=0.5 * association * subunit * subunit,
                    per_cycle=[spend(2, subunit), form(1, pair)])
    recruit = cycle(rate=association * pair * catalytic,
                    per_cycle=[move(1, catalytic, holo), spend(1, pair)])
    add = cycle(rate=activity * holo * ends * nucleotide,
                per_cycle=[move(1, ends, extended), spend(1, nucleotide), form(1, diphosphate)],
                publish_extent=True)


locus = cell.stock(nucleus, "polg2_promoter", U)
bound = cell.stock(nucleus, "polg2_gabp", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "polg2_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
single, pair, catalytic, holo, ends, dctp, extended = (
    cell.stock(matrix, name, U) for name in (
        "free_polg2", "polg2_dimer", "free_polg", "polg_holoenzyme",
        "matrix_dna_ends_accepting_c", "dctp", "matrix_dna_ends_plus_c",
    )
)
# Borrow MTERF1 promoter and delivery rates. Close POLG input over
# the pulse. Each holoenzyme binds two POLG2 and contributes one
# PPi per completed end to PPA2 irrespective of further additions.
parts: tuple[Component, ...] = (
    TerminationExpression(factor=dimer, locus=locus, bound=bound, message=message,
                          precursor=precursor, active=single).named("polg2_expression"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_polg2"),
    tr.MessageDecay(message=message, inactive=inactive).named("polg2_decay"),
    PolymeraseAssembly(subunit=single, pair=pair, catalytic=catalytic, holo=holo,
                       ends=ends, nucleotide=dctp, extended=extended, diphosphate=ppi).named("polg2_polymeraseassembly"),
    Access(pool=single).named("polg2_access"),
    degradation(single, 0.05 / T, source="Borrow free POLRMT loss scale."),
    degradation(holo, 0.05 / T, source="Assume intact complex retirement at POLRMT scale."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor,
                       single, pair, catalytic, holo, ends, dctp, extended)
}
