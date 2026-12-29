"""Assemble the eight-subunit COG complex from its two lobes, giving the
Golgi tethering sites a resolved source and a subunit ceiling.

R-HSA-6808819 (Reactome human release 99, in R-HSA-6807878 COPI-mediated
anterograde transport) is the COG complex at the Golgi membrane: COG1
Q8WTW3, COG2 Q14746, COG3 Q96JB2, COG4 Q9H9E3, COG5 Q9UP83, COG6 Q9Y2V7,
COG7 P83436 and COG8 Q96MW5. The complex's work is in this cell already --
l11_cog captures retrograde Golgi vesicles on `free_cog_sites` and fuses
them with a Golgi SNARE set, l11_cog4 runs the Rab6A-dependent reserved,
SCFD1-primed and trans states, and l11_ykt6 feeds the Q set those steps
consume -- but the complex itself was never built. l11_cog is explicit
that its sites are an effective capacity and not molecule counts, and the
pool simply starts at 0.5 U. This change assembles it from the eight
chains, so the sites have a source and a ceiling.

Free and assembled participants, at the right membrane. Two lobes, then a
bridge: COG1, COG2, COG3 and COG4 form lobe A, COG5, COG6, COG7 and COG8
form lobe B, and the two join through the COG1-COG8 contact to give the
octamer. That two-lobe architecture with a COG1-COG8 bridge is the
established organisation of the complex and is why the free subunit pools
here can hold a complete lobe without holding a tethering site: a lobe is
assembled protein that is not yet a functional tether. Each assembled
octamer becomes one unit of the existing `free_cog_sites` pool, so from
that point on every downstream step -- retrograde capture, golgin bridges,
the l11_copi_cis_tether draw and the l11_cog4 Rab6A states -- is unchanged
and simply has more or fewer sites to work with. The site pool keeps its
own `free_cog_sites_access` policy in l11_cog; nothing here adds a second.

How this changes local cargo transfer. It puts a stoichiometric floor
under Golgi tethering. Before, sites were a free parameter; now the
scarcest of eight chains sets how many can exist, and every chain that
goes into a lobe is unavailable to anything else. That matters because the
downstream capacity is already contested: free sites are shared by
retrograde capture, golgin bridges and the cis-tether route, and the SNARE
sets those fusions consume are shared with anterograde carriers. Vary one
subunit at matched others and compare retrograde Golgi membrane delivery,
golgin occupancy and BET1L available for AP5 retrieval.

Quantities. Measured and used as a bound rather than a rate: the primary
human hepatocyte totals of PMID 35579278 EV2 Tab3 cover six of the eight
subunits -- COG1 7.81e+04 (row 7633), COG7 4.81e+04 (row 5033), COG4
4.03e+04 (row 9150), COG3 3.85e+04 (row 8195), COG8 3.49e+04 (row 8259)
and COG6 1.78e+04 (row 10265) copies per cell. For a complex with one of
each subunit that 4.4-fold spread is itself the result: assembled COG
cannot exceed the least abundant subunit, so at most about a fifth of the
COG1 pool can be in a complete complex and most of each pool is
unassembled or in a lobe. That is the statement this implementation makes
structural. The numbers are whole-cell, without ploidy correction, Golgi
fraction, assembled fraction or a copies-to-U mapping, so no amount is set
from them and the subunit supplies stay at zero by default. The COG2
half-lives of 76.627 and 69.503 h (PMID 29449567 Data 2 row 954) are
gene-level, in hours with no mapping to T, and do not separate free from
assembled chain, so the orphan loss here is not taken from them. Borrowed:
the 1/(U U U T) four-partner association used for the ClC-7/Ostm1 assembly
in l11b_clcn7_ostm1, the 1/(U T) join of the HOPS precursor in l09_vps16
for the lobe bridge, and the 0.2/T orphan loss this cell uses for unpaired
subunits. Assumed: that each lobe forms in one step from its four chains,
since no assembly order or intermediate is resolved for either lobe at a
level this scale could use, and that assembly is irreversible, as the
other complex routes here assume. Limiting cases: the lobe composition is
treated as fixed, so no COG subcomplex acts as a tether on its own,
although lobe B subunits have reported functions outside the octamer; the
Golgi membrane recruitment of the finished complex is absorbed into the
site pool, which is already a membrane-face quantity in l11_cog; and that
pool keeps its 0.5 U starting amount, which is the lumped background this
route resolves and should be set to zero when comparing resolved assembly.
Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cog import cog as sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LobeAssembly(Component):
    source = (
        "R-HSA-6808819, one copy of each of eight subunits. COG1 to "
        "COG4 form lobe A and COG5 to COG8 form lobe B, the "
        "established two-lobe organisation of the complex. Assume each "
        "lobe forms in one step from its four chains at 1/(U U U T), "
        "the four-partner scale used for the ClC-7/Ostm1 assembly in "
        "l11b_clcn7_ostm1, since no ordered intermediate is resolved "
        "for either lobe at a useful level. Irreversible: the "
        "hepatocyte totals show most chains are not in a complex, "
        "which the orphan loss on the free pools accounts for, not "
        "disassembly. No subunit here is a tether on its own."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    lobe: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    assemble = cycle(rate=association * first * second * third * fourth,
                     per_cycle=[spend(1, first), spend(1, second), spend(1, third),
                                spend(1, fourth), form(1, lobe)], publish_extent=True)


class LobeBridge(Component):
    source = (
        "The two lobes join through the COG1-COG8 contact, which is why "
        "a complete lobe is assembled protein but not yet a tethering "
        "site. Borrow the 1/(U T) join of the HOPS precursor in "
        "l09_vps16; no rate is reported for lobe association. One "
        "octamer becomes one unit of the effective tethering capacity "
        "l11_cog owns, so Golgi membrane recruitment is absorbed into "
        "that pool rather than modelled again here. Irreversible."
    )
    lobe_a: Stock = reads_amount(U)
    lobe_b: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    join = parameter(1 / (U * T), nonnegative=True)
    bridge = cycle(rate=join * lobe_a * lobe_b,
                   per_cycle=[spend(1, lobe_a), spend(1, lobe_b), form(1, sites)],
                   publish_extent=True)


# One of each subunit per lobe and per octamer, counted in the chain balances
# until the octamer joins the site pool.
chains = tuple(cell.stock(cytosol, f"free_cog{n}", U) for n in range(1, 9))
lobe_a, lobe_b = (cell.stock(cytosol, name, U) for name in ("cog_lobe_a", "cog_lobe_b"))
states = (*chains, lobe_a, lobe_b)
parts: tuple[Component, ...] = (
    # Lobe assembly competes with orphan loss on every chain.
    *(Access(pool=chain).named(f"l11b_free_cog{n}_access")
      for n, chain in enumerate(chains, start=1)),
    LobeAssembly(first=chains[0], second=chains[1], third=chains[2], fourth=chains[3],
                 lobe=lobe_a).named("l11b_cog_lobe_a_assembly"),
    LobeAssembly(first=chains[4], second=chains[5], third=chains[6], fourth=chains[7],
                 lobe=lobe_b).named("l11b_cog_lobe_b_assembly"),
    LobeBridge(lobe_a=lobe_a, lobe_b=lobe_b, sites=sites).named("l11b_cog_lobe_bridge"),
    *(part for n, chain in enumerate(chains, start=1) for part in (
        synthesis(chain, 0 * U / T, source=(
            f"Optional folded COG{n} chain. Zero by default: no translation of "
            "it exists to reuse, and the hepatocyte totals carry no Golgi or "
            "assembled fraction and no copies-to-U mapping.")),
        degradation(chain, 0.2 / T, source=(
            f"Assume a 5 T orphan lifetime for unassembled COG{n}, the orphan "
            "convention this cell uses. The COG2 half-lives of 76.627 and "
            "69.503 h are gene-level and not mapped to T, and do not separate "
            "free from assembled chain.")),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
