"""Build the Rab7 GEF from its three chains, so the MON1A and MON1B
trimers compete for one CCZ1 and one RMC1 pool.

CPX-8152 (Complex Portal, human, ECO:0000353) is the MON1B variant of the
MON1-CCZ1 guanyl-nucleotide exchange factor: CCZ1 P86791, MON1B Q7L1V2
and RMC1 Q96DM3, all with unresolved copy number. Both variants are
already in this cell as finished trimers. l08_mcc carries the endosomal
MON1B/CCZ1B/C18orf8 pool that activates RAB7A and matures the early
cohort into peripheral late endosomes, supplied by an effective 0.05 U/T
assembly term; l11_mon1a carries a soluble MON1A trimer that is recruited
to the early membrane and runs its own exchange. Neither resolves the
subunits, so nothing in the cell showed what the complexes are built
from or what they share.

Which component is limiting. RMC1, by the event's own reference. PMID
33144569 (van den Boomen et al., Nat Commun 2020;11:5559; genome-wide
CRISPR screen on an endogenous cholesterol reporter, then characterisation
in human cells) identifies C18orf8 -- RMC1 -- as a core subunit of the
mammalian Mon1-Ccz1 GEF for Rab7 that is required for complex stability
and function, and shows C18orf8-deficient cells lack Rab7 activation and
have severe late endosome morphology and endosomal LDL trafficking
defects. CCZ1 is limiting in the same way, since the same work abolishes
the downstream output in Ccz1-deficient as well as Mon1A/B-deficient
cells. Here both chains are declared once, as cytosolic pools, and the
MON1 paralog is the subunit that distinguishes the two complexes.

What competing assembly draws from the same stock. The MON1A trimer. One
CCZ1 and one RMC1 go into either complex, so assembling CPX-8152 takes
them away from the MON1A variant of l11_mon1a and vice versa, and the
MON1A and MON1B chains compete only indirectly, through those two shared
pools. This is why the two routes could not previously be compared: each
was handed a finished trimer. With assembly resolved, raising MON1B at
fixed CCZ1 and RMC1 shifts exchange capacity from the MON1A route's own
Rab7 exchange onto the l08_mcc conversion, and starving RMC1 shuts both
down, which is the C18orf8 result.

What the completed assembly does. The MON1B trimer assembled here is
recruited to the RAB5-positive early membrane, reusing the MembraneBinding
component of l11_mon1a unchanged, and joins the endosomal pool l08_mcc
reads as its GEF. From there the existing RabConversion loads RAB7A with
GTP and the RAB7A-GTP drives early membrane into the peripheral late pool,
which KIF3 and dynein then move, which Armus (l11_armus) resets, and which
l11_gapvd1 feeds. PMID 33144569 takes it one step further than this cell
can: active Rab7 interacts with the NPC1 cholesterol transporter and
licenses lysosomal cholesterol export, abolished in C18orf8-, Ccz1- and
Mon1A/B-deficient cells and restored by constitutively active Rab7. NPC1
itself is not in this cell -- only its luminal partner NPC2 (l09_npc2) --
so that arm is recorded here and left unimplemented rather than guessed
at; it is the natural next step for whoever adds NPC1.

Quantities. Measured: none of the rates. The packet's primary human
hepatocyte total of 3.58e+04 CCZ1 copies per cell (PMID 35579278 EV2 Tab3
row 5047) is whole-cell, with no ploidy correction, no cytosolic or
endosomal fraction, no assembled fraction, and no copies-to-U mapping, and
the two trimers' own amounts are already set by their owners, so no chain
amount is taken from it; it is recorded as the only abundance evidence
available. The Complex Portal gives copy numbers as (0), unresolved, so
the 1:1:1 stoichiometry used here comes from PMID 33144569 treating
C18orf8 as a core subunit of the trimer and not from a measured count.
Borrowed: the 1/(U U T) ternary assembly scale used elsewhere in this
cell for three-partner association, the MembraneBinding recruitment and
release of l11_mon1a with its reconstituted PI3P-dependent membrane
fraction, and the 10 T soluble trimer lifetime of l11_mon1a. Assumed: the
0.2/T orphan-chain loss, half the trimer lifetime, following the orphan
convention of l11_cdc50b for unpaired pump subunits; and irreversible
assembly, so no finished trimer returns a chain -- PMID 33144569 reports
that the complex is destabilised without C18orf8, which argues for slow
exchange but gives no rate. Limiting case: l08_mcc keeps its own 0.05 U/T
effective supply of finished endosomal trimer, which its note describes as
net assembly balancing loss. That is the lumped version of this route and
should be set to zero when comparing resolved assembly, as l05_atp8b2 and
l11_cdc50b ask for their own preassembled backgrounds; left on, the two
add. Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_mcc as mcc, l11_mon1a as variant_a
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrimerAssembly(Component):
    source = (
        "CPX-8152 and CPX-8153 with PMID 33144569, which makes C18orf8 "
        "a core subunit required for stability and function of the "
        "Mon1-Ccz1 Rab7 GEF. One MON1 paralog, one CCZ1 and one RMC1 "
        "per trimer: the Complex Portal leaves all three multiplicities "
        "unresolved, so 1:1:1 follows the paper's description of a "
        "trimer rather than a count. Assume a ternary association at "
        "1/(U U T), the scale this cell uses for three-partner steps, "
        "and treat it as irreversible, as the other subunit-assembly "
        "routes here do; the destabilisation seen without C18orf8 "
        "argues the finished complex does not readily shed a chain, "
        "but no exchange rate is reported. Folding, nucleotide state "
        "and any assembly chaperone are absorbed into the coefficient."
    )
    mon: Stock = reads_amount(U)
    ccz: Stock = reads_amount(U)
    rmc: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * mon * ccz * rmc,
                     per_cycle=[spend(1, mon), spend(1, ccz), spend(1, rmc), form(1, trimer)],
                     publish_extent=True)


class VariantBRecruitment(variant_a.MembraneBinding):
    source = (
        "Reuse the l11_mon1a membrane step unchanged for the MON1B "
        "trimer, so the two variants reach the early membrane on "
        "identical terms: the reconstituted Mon1-Ccz1 association of "
        "PMC7239660, 34% with PI3P and PI(3,5)P2 against 21% neutral, "
        "borrowed as a scale and not as a human occupancy measurement, "
        "with 1 T relaxation and protection while bound. The bound "
        "pool is the endosomal trimer l08_mcc already reads as its "
        "GEF, so no second MON1B exchange reaction is added."
    )


# One MON1 paralog, one CCZ1 and one RMC1 in every assembled trimer, counted in
# the same chain balances until the trimer is retired by its own owner.
ccz1, rmc1, mon1a, mon1b, soluble_b = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_ccz1", "cytosolic_rmc1", "cytosolic_mon1a", "cytosolic_mon1b",
        "soluble_mon1b_ccz1_c18orf8",
    )
)
parts: tuple[Component, ...] = (
    # Both assemblies and orphan loss draw on CCZ1 and RMC1; each MON1 chain is
    # drawn on by its own assembly and its loss. The soluble MON1B pool keeps
    # the share declared inside MembraneBinding, so it gets no second policy.
    *(Access(pool=pool).named("l11b_" + label + "_chain_access") for pool, label in (
        (ccz1, "ccz1"), (rmc1, "rmc1"), (mon1a, "mon1a"), (mon1b, "mon1b"),
    )),
    TrimerAssembly(mon=mon1a, ccz=ccz1, rmc=rmc1,
                   trimer=variant_a.free).named("l11b_mon1a_trimer_assembly"),
    TrimerAssembly(mon=mon1b, ccz=ccz1, rmc=rmc1,
                   trimer=soluble_b).named("l11b_mon1b_trimer_assembly"),
    VariantBRecruitment(early=mcc.early, free=soluble_b,
                        bound=mcc.mcc).named("l11b_mon1b_membrane_binding"),
    *(part for pool, label in ((ccz1, "CCZ1"), (rmc1, "RMC1"),
                               (mon1a, "MON1A"), (mon1b, "MON1B"))
      for part in (
          synthesis(pool, 0 * U / T, source=(
              "Optional folded " + label + " chain. Zero by default: no "
              "translation of it exists to reuse, and the hepatocyte total "
              "for CCZ1 cannot be mapped to U.")),
          degradation(pool, 0.2 / T, source=(
              "Assume a 5 T orphan lifetime for unassembled " + label + ", half "
              "the 10 T soluble trimer lifetime of l11_mon1a, following the "
              "orphan convention l11_cdc50b uses for unpaired pump subunits.")),
      )),
    degradation(soluble_b, 0.1 / T, source=(
        "Match the 10 T soluble trimer lifetime l11_mon1a assumes for the "
        "MON1A variant. Its three chains are retired with it.")),
)
# Empty by default: the route runs only when the chains are supplied.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
