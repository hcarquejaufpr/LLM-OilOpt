# Publication gate and Zenodo sequence

Read-only live checks on 2026-12-03: public v1.0-paper ->9aaaf748c4895a5fc84523808df70794ad1916ab and v1.0.1 ->4362ee0c83ea5c9519de15c5404741a2ec69ea60; v1.1-paper was not present. The repository has an active webhook to zenodo.org subscribed to release events. No test event, release or deposit was triggered. This verifies the GitHub side, not future archival success.

Historical archives: v1.0-paper DOI10.5281/zenodo.23865034; v1.0.1 DOI10.5281/zenodo.23897265; concept DOI10.5281/zenodo.23865033. Preserve these versions and their identifiers.

After the author reviews the exact local commit/tag and explicitly authorizes publication: recheck remote tag availability; push only the approved publication branch/tag; create the approved GitHub release; wait for the Zenodo archive; then verify tag/commit, author metadata, license boundaries, archive checksum and new version DOI. Only then update the article's version-specific link/DOI. No new DOI is asserted in this candidate.
