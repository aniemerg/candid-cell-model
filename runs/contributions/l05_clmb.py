"""Q96GX8 CLMB (calcimembrin, C16orf74). A lipid-anchored membrane
protein that recruits calcineurin A and is itself its substrate.

UniProt Q96GX8 and the reports it cites (PMID 28881575, PMID
41224739, human protein in cultured cells): CLMB is N-myristoylated
and S-palmitoylated at the plasma membrane. Phospho-Thr44 CLMB binds
calcineurin A (PPP3CA) through a PxIxIT docking motif and brings it
to the membrane. Dephosphorylation needs two CLMB per PPP3CA: one
holds the enzyme through PxIxIT while a second is dephosphorylated
through its LxVP motif. The T44A change abolishes the interaction.
Expression is restricted (pancreas, brown and beige adipocytes), so
the supply here is an assumed scale for an expressing cell and
should be set to zero elsewhere.

Finite supply: phospho-CLMB is both the docking site and the
substrate, so recruitment is self-limiting. Shared partner: one free
PPP3CA from the pool of l02_myoz3 that Z-disc calsarcin and CSRP3
assemblies, MYOZ1 and atrogin-1 tagging also draw on. Compare free
and Z-disc calcineurin as CLMB supply and the Thr44 kinase rate vary.
PPP3CA is conserved over free + membrane-held + its other states.
CLMB is conserved over unphosphorylated + phospho-Thr44 + held, apart
from supply and loss. One ATP per mark, one phosphate returned per
removal, enzyme retained.

Absorbed or unresolved: the Thr44 kinase is not identified, so an
effective first-order marking rate with ATP stands in for it.
Calcium and calmodulin gating of calcineurin, the regulatory B
subunit and other PPP3C isoforms are absorbed into the rates.
Promotion of PRKAR2B dephosphorylation and PKA activity is by
similarity to mouse only and is not modeled; the cell has no RII
phospho state. Lipid modification is assumed complete. All rates are
assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_myoz3 import calcineurin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneRecruitment(Component):
    source = (
        "UniProt Q96GX8 with PMID 28881575 and PMID 41224739. Assume 1:1 "
        "PxIxIT docking of phospho-Thr44 CLMB at 1/(U T) with 2 T "
        "residence, dephosphorylation of a second phospho-CLMB by the "
        "held enzyme at 2/(U T), and marking by an unidentified kinase "
        "at 0.5/(U T) of ATP."
    )
    marked: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    marking = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * marked * enzyme,
                 per_cycle=[spend(1, marked), spend(1, enzyme), form(1, held)],
                 publish_extent=True)
    undock = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, marked), form(1, enzyme)])
    # The held enzyme is retained; the second CLMB is the substrate.
    strip = cycle(rate=activity * held * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)],
                  publish_extent=True)
    mark = cycle(rate=marking * bare * atp,
                 per_cycle=[move(1, bare, marked), move(1, atp, adp)])


bare = cell.stock(cytosol, "membrane_clmb_unphosphorylated", U)
marked = cell.stock(cytosol, "membrane_clmb_pthr44", U)
held = cell.stock(cytosol, "membrane_clmb_ppp3ca", U)
parts: tuple[Component, ...] = (
    MembraneRecruitment(marked=marked, bare=bare, enzyme=calcineurin, held=held,
                        atp=atp_c, adp=adp_c, pi=phosphate_c).named("l05_clmb_recruitment"),
    # Marking and loss draw on the bare form; docking and removal on the marked form.
    Access(pool=bare).named("l05_clmb_bare_access"),
    Access(pool=marked).named("l05_clmb_pthr44_access"),
    synthesis(bare, 0.01 * U / T, source=(
        "Assumed. No Translation exists. A small supply for an "
        "expressing cell, a tenth of the 1 U free calcineurin at "
        "balance. Set to zero for a non-expressing cell."
    )),
    degradation(bare, 0.1 / T, source=(
        "Assume 10 T lifetime of the unphosphorylated form, with the "
        "marked and enzyme-bound forms protected."
    )),
)
# No CLMB at the start, so recruitment grows in from supply and the
# comparison with and without supply begins from the same cell.
start: dict[Stock, Quantity] = {bare: 0 * U, marked: 0 * U, held: 0 * U}
