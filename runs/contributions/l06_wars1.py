"""Optional upstream Trp requirement on the existing Q-sensitive cohort.

For a pulse move ribosomes from translation.free to waiting and provide loaded eEF1A1 and
tryptophan. Follow l06_queuine.product and l10_exchange.pump hydrolysis
with and without active WARS1 supply. Count a single incorporated Trp per
advance, conserve charged + ternary + empty tRNA and include released AMP in the
adenylate balance. No Trp dependence assigned to untracked peptides.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_queuine as q, l10_exchange as energy
from runs.contributions.l05_dtd1 import amp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrpCharging(Component):
    source = (
        "P23381 GO:0004830 reaction and rows 209467-8 (IEA). PMID 19941862 "
        "human TrpRS aminoacylation assays distinguish active cofactor-loaded "
        "enzyme from inactive protein. Count only active cytosolic sites. "
        "Assume buffered metal availability and a low-substrate rate law "
        "for a limited pulse. ATP allocation uses the existing shared ceiling."
    )
    enzyme: Stock = reads_amount(U)
    trp: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    charging = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=charging * enzyme * trp * empty * atp,
        per_cycle=[spend(1, trp), spend(1, empty), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_wars1", U)
trp = cell.stock(cytosol, "tryptophan", U)
empty = cell.stock(cytosol, "empty_trna_trp", U)
charged = cell.stock(cytosol, "charged_trna_trp", U)
waiting = cell.stock(cytosol, "trp_waiting_ribosomes", U)
# WARS1 forms a 2-chain enzyme. Mature WARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
wars1_assembly = homomer(
    "WARS1", cytosol, enzyme, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P23381 (WARS1), RHEA:24080, PMID 28369220. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(wars1_assembly.chain, 0.025 * U / T, source="Lump WARS1 production and cofactor loading.")
loss = degradation(enzyme, 0.05 / T, source="Illustrative slow loss balanced initially.")
ligase = TrpCharging(enzyme=enzyme, trp=trp, empty=empty, charged=charged,
                     atp=energy.atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (supply, loss, ligase)
# Synthetic rates allow turnover on the T scale at unit inputs. No added
# amino acid or pre-engaged ribosomes by default. The charge extent tracks provenance.
start: dict[Stock, Quantity] = {
    enzyme: 0.5 * U, trp: 0 * U, empty: 1 * U, charged: 0 * U,
    waiting: 0 * U,
}


# WARS1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "WARS1", wars1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *wars1_assembly.parts)
start.update(wars1_assembly.start)
