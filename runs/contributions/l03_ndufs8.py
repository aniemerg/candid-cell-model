"""O00217 RHEA:29091 applies only to assembled complex I.
PMC8577454 describes the N6a and N6b [4Fe-4S] centers of
NDUFS8 in the Q module. Count NDUFS7 with its separate N2
cluster in the complementary set.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import motor, atp_m, adp_m, phosphate
from runs.contributions.l06_fdxr import reduced, oxidized
from runs.contributions.l01_niaufx import LateCluster, machinery, small
from runs.contributions.l03_ndufs2 import module
from runs.contributions.l03_ndufv1 import ComplementarySet
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RelayLoading(LateCluster):
    source = (
        "Borrow late matrix ISC pairing and implicit reducing power. "
        "Assume equivalent sites and one T per loading at 2 U small "
        "clusters and unit machinery. Leave N6a vs N6b order open."
    )


class QAssembly(ComplementarySet):
    source = (
        "Assume one fully loaded NDUFS8 per precursor containing "
        "NDUFS2, NDUFS3 and NDUFS7 with one T unit assembly time. "
        "Place this cohort before the optional NDUFAF7 step."
    )


apo, partial, holo, rest = (
    cell.stock(matrix, name, U) for name in (
        "apo_ndufs8", "single_cluster_ndufs8", "loaded_ndufs8", "q_module_without_ndufs8",
    )
)
class TerminalLoading(Component):
    source = (
        "MAR20184. Count each small cluster as ready for "
        "HSCB/HSPA9 handoff. Charge one ATP per handoff onto "
        "a GLRX5 carrier pair with GSH ligands implicit. Pool "
        "ISCA1:ISCA2 and IBA57 as the existing late machinery. "
        "PMC7456137 reconstituted human aconitase maturation "
        "with these factors. Assume the same reductive coupling "
        "for NDUFS7 N2 (O75251, PMC8577454), with rapid delivery "
        "from late machinery. Gate on available apo client to select a dedicated "
        "pulse. Rate one handoff/T at unit inputs, "
        "then use l06_fdxr fusion coefficient with loaded donors."
    )
    machinery: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * U * U * T), nonnegative=True)
    fusion = parameter(0.125 / (U * U * U * U * T), nonnegative=True)
    handoff = cycle(
        rate=bind * motor * helper * small * free * atp * (2 * apo / (1 * U + apo)),
        per_cycle=[move(1, free, loaded), spend(1, small), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    load = cycle(
        rate=fusion * machinery * loaded * loaded * donor * apo,
        per_cycle=[move(2, loaded, free), move(2, donor, recycled), move(1, apo, holo)],
        publish_extent=True,
    )


class MatrixProtection(Component):
    source = (
        "A1L188 PMID 37159021. Select oxidized full-length NDUFAF8 "
        "in matrix after import. Use its association with NDUFAF5 "
        "as a reversible protected state after PYURF maturation. "
        "Assume 1 T capture at unit inputs, 2 T contact, unchanged "
        "hydroxylation and protection of both factors while bound."
    )
    helper: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * helper * enzyme,
                 per_cycle=[move(1, enzyme, held), spend(1, helper)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, enzyme), form(1, helper)])


class S7Hydroxylation(Component):
    source = (
        "Q5TEU4 PMID 27226634. Human NDUFAF5 mediates early "
        "NDUFS7 Arg111 hydroxylation. Test the modified cohort "
        "with modification after NDUFS2:3:7 association, before "
        "NDUFS8 entry. Oxygen donor and redox chemistry unresolved. "
        "Buffer cosubstrates without assuming SAM methyl transfer. "
        "Assume one event per T at unit client and factor."
    )
    protected: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    process = cycle(rate=activity * (factor + protected) * client,
                    per_cycle=[move(1, client, marked)], publish_extent=True)


class TerminalAssembly(ComplementarySet):
    source = (
        "Pool NDUFS2 and NDUFS3 as the initial pair. Require "
        "N2 occupancy before admitting one NDUFS7, assuming "
        "1 T assembly at unit partner. Ordering relative to "
        "NDUFS8 is illustrative. No autonomous quinone reduction."
    )


# Closed helper and carrier cohorts alongside apo7. Exclude
# GLRX5 already committed to BOLA3. One carrier pair holds
# one small cluster. Residual loaded carrier still counts one
# ATP spent. Completed N2 costs two ATP and two FDX2 electrons.
hscb = cell.stock(matrix, "active_hscb", U)
carrier = cell.stock(matrix, "glrx5_pair_n2", U)
occupied = cell.stock(matrix, "glrx5_pair_n2_loaded", U)
apo7 = cell.stock(matrix, "apo_ndufs7", U)
loaded7 = cell.stock(matrix, "n2_loaded_ndufs7", U)
pair = cell.stock(matrix, "ndufs2_ndufs3_pair", U)
unmodified = cell.stock(matrix, "n2_loaded_q_trio_before_hydroxylation", U)
ndufaf5 = cell.stock(matrix, "matrix_face_ndufaf5", U)
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation

helper = cell.stock(matrix, "oxidized_matrix_ndufaf8", U)
protected = cell.stock(matrix, "matrix_ndufaf8_ndufaf5", U)
parts: tuple[Component, ...] = (
    TerminalLoading(machinery=machinery, small=small, motor=motor, helper=hscb,
                    free=carrier, loaded=occupied, atp=atp_m, adp=adp_m, pi=phosphate,
                    donor=reduced, recycled=oxidized, apo=apo7, holo=loaded7),
    TerminalAssembly(loaded=loaded7, partners=pair, complete=unmodified),
    MatrixProtection(helper=helper, enzyme=ndufaf5, held=protected),
    Access(pool=ndufaf5).named("ndufaf5_association"),
    # SDHB and Rieske handoffs (l02_hscb, l02_hscb_rieske) both hold free HSCB.
    Access(pool=hscb).named("active_hscb_access"),
    Access(pool=helper).named("ndufaf8_association"),
    degradation(helper, 0.1 / T, source="Assume free lifetime half that of mature NDUFAF5."),
    S7Hydroxylation(protected=protected, factor=ndufaf5, client=unmodified, marked=rest),
    RelayLoading(machinery=machinery, small=small, apo=apo, holo=partial).named("ndufs8_first"),
    RelayLoading(machinery=machinery, small=small, apo=partial, holo=holo).named("ndufs8_second"),
    QAssembly(loaded=holo, partners=rest, complete=module),
)
# Closed pulse. PMID 29449567 Data 2 row 2972 hepatocyte half-lives
# 129.087 and 125.844 h do not isolate intermediate turnover.
# Vary small clusters with apo and rest. Each completed relay costs
# four small clusters that otherwise could supply NDUFV2 or MOCS1.
# Replace rest by pair and apo7 to include N2 explicitly. Completing
# all three centers now requires six [2Fe-2S] inputs per module.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (apo, partial, holo, rest, apo7, loaded7, pair)
}
# Supply an oxidized FDX2 cohort to compare ACO2 and N2 demand.
start.update({hscb: 1 * U, carrier: 2 * U, occupied: 0 * U})
# At fixed N2 supply compare early Q recruitment with low and
# unit factor. Both trios retain one N2 and each modified trio
# gains one O atom from the untracked donor. Include turnover of
# free NDUFAF5 via l02_pyurf. Initial rest denotes already modified units. Exclude
# unmodified completion here without claiming it is impossible.
start.update({ndufaf5: 1 * U, unmodified: 0 * U})
# At equal mature NDUFAF5 pulse vary oxidized helper and compare
# later NDUFS7 processing. Count held once in both factor balances.
start.update({helper: 0 * U, protected: 0 * U})
