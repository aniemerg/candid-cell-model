"""WNT5A takes FZD5 and ROR2 off the surface through a shared AP-2 pit.

R-HSA-5140747 (Reactome human release 99, WNT5A-dependent internalization
of FZD2, FZD5 and ROR2) is a BlackBoxEvent with the AP-2 subunits AP2A1,
AP2A2, AP2B1, AP2M1, AP2S1 and CLTA listed as regulation, so the adaptor
and coat are the regulators the event names. Its own references
PMID 19910923 and PMID 19582886 are taken from the packet as data.

  PMID 19910923 (Sato, Yamamoto, Sakane, Koyama, Kikuchi, EMBO J 2010
  29:41-54): Wnt5a binds Frizzled-2 and, with ROR2, is taken up by a
  clathrin-dependent route, and that uptake is needed for the branch of
  Wnt5a signalling it carries. The receptor set and the clathrin
  dependence are the measured content used here.

What limits the step, and what the product changes. The incoming partners
are the ligand, the receptor and the co-receptor, and the limiting
regulator is the AP-2 pit: entry reuses the l11_kiaa0319 direct selection
on the complete l11_aak1 neck, which already holds AP2, clathrin, EPN3 and
PIP2, together with one bud-ready membrane unit and one GTP. So this cargo
competes for pits with LDL (l11_ldl_clasp), KIAA0319, the arrestin cargo of
l11_avpr2_arrb and l11_adrb2_arrb, and the FZD4 route of l11_fzd4_arrb2,
and no second adaptor or coat pool is declared. The product is a receptor
removed from the surface: surface_fzd5 falls, so the next use of that pool
in l09_fzd5, WNT3A capture and RNF43 marking, has less receptor to work
with. That is the material coupling, with the shared pit as the regulator
and the surface pool as the contested product.

Receptor set. FZD5 is the paralogue this cell already holds (l09_fzd5), so
it stands for the FZD2/FZD5 pair of the event and no FZD2 pool is declared;
the source's own experiments are strongest for FZD2, and transferring them
to FZD5 is an assumption recorded below. ROR2 is new and is declared here,
with its supply and loss owned here.

Ligand. WNT5A is the pool l11_fzd4_arrb2 declares. There it is read as an
occupancy proxy for a FZD4 complex Reactome leaves unresolved; this event
names WNT5A as an input, so here one ligand is resolved into the ternary
complex and returned when it comes apart. Both treatments are deliberate
and noted in both files.

Counts. The surface complex holds one WNT5A, one FZD5 and one ROR2, each
counted in its own balance; the neck state adds a complete l11_aak1 neck;
the internal state keeps all three. Scission returns clathrin, EPN3 with
PIP2, AMPH and dynamin and moves one membrane unit to the coated patch,
exactly as the reused selection does for its own cargo.

Suggested comparison, not run here: at a supplied FZD5 cohort and a WNT5A
pulse, vary ROR2 between 0 and 1 U and follow internal complex, surface
FZD5 left for WNT3A, and pit occupancy against the other cargo.

Values. Measured and not mapped: hepatocyte AP2A2 1.94e+05 and AP2B1
4.69e+05 copies/cell (PMID 35579278 EV2 Tab3 rows 2772 and 4933) and the
AP-2 and CLTA half-lives of 38 to 92 h in two replicates (PMID 29449567
Data 2 rows 250 to 253 and 914); neither fixes U or T, the subunits are
declared in l11_ap2a1, l11_ap2a2, l11_ap2b1 and l11_ap2m1 and the assembled
neck in l11_aak1, so nothing is added for them and no loss is duplicated.
No ROR2 abundance or half-life is in the packet, and the source gives no
affinity for the ternary complex. Borrowed: 1/(U U T) ternary encounter and
2 T residence, the scale this cell uses for such contacts, taken from the
FZD5-WNT3A capture in l09_fzd5 and extended by one partner; the whole entry
step, with its 1/T selection, 2 T abort and lumped GTP cost, from
l11_kiaa0319; a 10 T surface lifetime for ROR2 from the FZD5 cohort in
l09_fzd5. Assumed: one ligand, one receptor and one co-receptor per
complex, with no stoichiometry reported; FZD5 stands in for the FZD2 arm,
since the paralogue is present and the event groups them; the receptor and
co-receptor cohorts rest at 0 U with optional supply, as l09_fzd5 does, so
the route is inert until a cohort and a WNT5A pulse are supplied and the
default cell is unchanged; the onward sorting of the internal complex,
recycling against degradation, is not resolved by the source and is left to
its owner, so FZD5 and ROR2 counted inside it are unknown rather than zero
at the surface.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_fzd5 import free as fzd5
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_fzd4_arrb2 import wnt5a
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TernaryCapture(Component):
    source = (
        "PMID 19910923 Wnt5a with FZD2 and ROR2 in human cells. Assume one "
        "of each per complex, a 1/(U U T) encounter at unit partners and "
        "2 T residence, extending the l09_fzd5 WNT3A capture by one "
        "partner. No affinity or order of assembly is reported, so the "
        "single encounter absorbs whichever pair forms first and the "
        "ligand is returned intact when the complex comes apart."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    coreceptor: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * ligand * receptor * coreceptor,
                    per_cycle=[spend(1, ligand), spend(1, receptor), spend(1, coreceptor),
                               form(1, complex)], publish_extent=True)
    release = cycle(rate=escape * complex,
                    per_cycle=[spend(1, complex), form(1, ligand), form(1, receptor),
                               form(1, coreceptor)])


class Ror2Entry(DirectSelection):
    source = (
        "PMID 19910923 clathrin-dependent uptake of the Wnt5a receptor "
        "set, with the AP-2 subunits and CLTA named as regulation in "
        "R-HSA-5140747. Keep the l11_kiaa0319 assumptions: one surface "
        "cargo unit per assembled neck, accessible mu2, 1/T selection, "
        "2 T abort and one lumped GTP per departure. The pit carries the "
        "adaptor and coat, so none is declared here."
    )


ror2, surface, captured, internal = (
    cell.stock(cytosol, name, U) for name in (
        "surface_ror2", "wnt5a_fzd5_ror2", "wnt5a_fzd5_ror2_ap2_neck",
        "internal_wnt5a_fzd5_ror2",
    )
)
parts: tuple[Component, ...] = (
    TernaryCapture(ligand=wnt5a, receptor=fzd5, coreceptor=ror2,
                   complex=surface).named("l11_wnt5a_fzd5_ror2_capture"),
    # Dissociation and pit selection both draw on the surface complex.
    Access(pool=surface).named("wnt5a_fzd5_ror2_access"),
    Ror2Entry(surface=surface, pit=neck, captured=captured, internal=internal, membrane=bud,
              patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
              donor=gtp, released=gdp, pi=phosphate_c).named("l11_fzd5_ror2_entry"),
    synthesis(ror2, 0 * U / T, source="Optional surface ROR2 cohort, as for FZD5 in l09_fzd5."),
    degradation(ror2, 0.1 / T, source="Borrow the 10 T surface lifetime used for FZD5."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ror2, surface, captured, internal)}

parts = (*parts, *shared_draws(ror2))
