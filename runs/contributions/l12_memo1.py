"""R-HSA-6785636, R-HSA-6785648, PMIDs 18045866 and 18955552.
Select the NRG1:ERBB3:ERBB2 subset. Resolve one MEMO-compatible
HER2 phosphotyrosine separately from the PTPN18 Y1248 cohort.
Lump phosphorylation and immediate capture in this branch, with
phosphate removal on departure. Exclude simultaneous HER3 marking
as a residence approximation. Buffer phosphatase and water.

Compare PI3K recruitment and combined DIAPH1 elongation at matched
NRG1 with varying MEMO1. Both states hold one receptor pair, ligand,
phosphate and MEMO1. Retained also holds one RhoA-GTP and one formin
dimer. Assume release precedes GTP hydrolysis. Hepatocyte copy counts
(PMID 35579278) cannot set the accessible cortical fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_erbb3 import pair, atp_c, adp_c
from runs.contributions.l02_arhgap18 import dimers, signal, actb_protein, filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalMemo(Component):
    source = (
        "Assume one active heterodimer per tail modification, unit "
        "input encounters in 1 T and 2 T residence. Engaged DIAPH1 "
        "uses l02_arhgap18 maximal 0.5/(U T) growth with ATP implicit. "
        "Assume rapid local RhoA-formin pairing during recruitment."
    )
    receptor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    dia: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(rate=binding * receptor * factor * atp,
                 per_cycle=[move(1, receptor, bound), spend(1, factor), move(1, atp, adp)])
    reset = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, receptor), form(1, factor), form(1, pi)])
    recruit = cycle(rate=recruitment * bound * rho * dia,
                    per_cycle=[move(1, bound, held), spend(1, rho), spend(1, dia)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, bound), form(1, rho), form(1, dia)])
    grow = flow(source=monomer, target=polymer, rate=elongation * held * monomer, publish_total=True)


memo, bound, retained = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_memo1", "nrg1_her3_pher2_memo1", "nrg1_her3_pher2_memo1_rhoa_diaph1")
)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("memo1_receptor_access"),
    CorticalMemo(receptor=pair, factor=memo, bound=bound, rho=signal, dia=dimers, held=retained,
                 monomer=actb_protein, polymer=filament, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
