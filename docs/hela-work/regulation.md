# Transcription inputs to pick up

Choose a target, input or evidence class in [regulation.tsv](regulation.tsv). For example, take `R.FOS.ELK1` together with [`G.FOS`](genome.tsv) to link a promoter to an active factor. Check the current implementation for that key before starting. This is the starting inventory at `b7e24a58a`. Use this table directly. It includes the integration branch’s optional inputs.

## Starting inventory

| Filter on `group` | Rows | Distinct targets | What the model already uses |
| --- | ---: | ---: | --- |
| signed | 2,773 | 1,054 | [CollecTRI via OmniPath](https://doi.org/10.1093/nar/gkad841) across contexts. 2,326 positive and 447 negative inputs before combining partners. |
| extension | 38 | 38 | Optional links. HeLa ChIP supports binding. Perturbations in other cells supply 27 positive and 11 negative signs. |
| legacy | 6 | 6 | ELK1, ERK, ATF4 and the [cyclin D1 response](../../runs/hela/early_response.py) retain their own logic outside the signed network. |
| panel | 140 | 140 | Optional EGF response. Includes 19 induced and 13 projected targets outside the pulse. |
| ISR | 48 | 48 | ATF4 and CEBPG combine HeLa promoter coverage with U2OS dependence. |
| ER | 36 | 36 | Additional ATF6 and spliced XBP1 targets. HERPUD1 gets one combined gate. |
| rapid, feedback, secondary | 6 | 6 | JUN induction, FOS autorepression, three KLF6 routes and EGR1 control of RRN3. |

These 3,047 rows describe 3,033 distinct input keys across all switches. Target sets overlap. They cover 1,232 of the 6,036 pulse genes and 32 other genes. These are candidate assignments. They do not establish simultaneous activity, direct binding or [demonstrated behavior](../hela-goals.md). Filter on `in_pulse=1` to stay within the pulse. For the remaining 4,804 pulse genes, join [genome.tsv](genome.tsv) by gene and look for a versioned signed human source. Preserve identity conflicts and missing signs separately.

## How to extend an input

1. Use `target` and `target_accession` to match the shared expression row. Trace `source` and `owner` under [runs/hela](../../runs/hela/). The sign is the modeled direction. Evidence IDs come from the cited source rows or owning code and may describe another context. `switch` gives the controlling option. See response options for prerequisites. A plus joins conditions.
2. Use `next_step` to choose work. For `locate_site` or `locate_joint_site`, establish the factor, element and versioned transcript using independent evidence. For `resolve_peak`, localize the ChIP signal and resolve ambiguous starts. For `resolve_factor`, MAPK1 is an upstream proxy. Identify the DNA-binding regulator. For `resolve_partner_site` or `resolve_repressor_site`, identify partners, competition and binding context. For `resolve_access`, connect existing occupancy to changing locus accessibility.
3. Group by `input_id` before applying the sign. Fourteen partner routes each combine two raw signed links, leaving 2,759 base inputs. A colon joins participants in one response. A vertical bar joins alternatives. Reserve each participant–target pair when adding a new source. For example, a second report of FOS acting on PLAUR belongs with its FOS:JUN input. Retain conflicting evidence without adding a second effect.
4. Check `modifiers` before replacing a rule. Optional family rules substitute upstream activities. Rapid initiation replaces the FOS, JUNB, DUSP1 and JUN drives, including 24 signed JUN rows. ELK1 on FOSL1 moves to the follow-up panel when enabled. Cooperative ATF4 induction preserves basal deficits for ASNS, CHAC1, DDIT3 and TRIB3. Existing ER, HIF and ATF4 inducible terms share signed rows. Keep one owner for each increment. Check the optional MSK contribution to NR4A targets separately.
5. Reuse competent nuclear amounts, specify site availability and binding and release, then combine partner and repressor effects once per transcript. Name any unknown association, release and initiation parameters with units. Feed a single request in copies per cell per hour into [the shared RNA pathway](../../runs/hela/unified.py). Reserve new protein production, RNA loss and export for the existing owners.

The inventory covers regulators of the modeled gene requests. It excludes global machinery, imposed RNA responses, downstream mRNA stability changes and Pol I recruitment to 47S rRNA.
