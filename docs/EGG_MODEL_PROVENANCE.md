# External Egg input provenance and redistribution boundary

Observed upstream source: https://github.com/equinor/flownet-testdata, local checkout commit `30d01907f0f8fea4483a12f7a3a2b499a2ea2330`, path `egg/input_model/egg.tar.gz`.

- Archive SHA-256: `edbbcbb9aa22466a40b5f6dbd4554490b983b875c68bd67d2f1dd174b1a65413`.
- Member `egg/EGG_MODEL_ECL.DATA`, 4359 bytes, SHA-256: `21b8030d8b1e2aa242abee8674742696930c2b0659741c30824c416d33326f36`.

The member hash matches the internally preserved local deck. This confirms the examined input-deck identity; it does not mean that every modified campaign schedule/include is identical to the untouched upstream distribution. Recorded controls/schedules and input hashes remain necessary for a physical rerun. This audit did not execute Flow.

The upstream README attributes Egg to Jansen and 4TU.ResearchData and points to 4TU general terms; it does not grant this project's MIT license to the external inputs. Primary links:

- https://github.com/equinor/flownet-testdata#license--acknowledgements
- https://github.com/equinor/flownet-testdata/blob/30d01907f0f8fea4483a12f7a3a2b499a2ea2330/egg/README.md
- https://doi.org/10.4121/uuid:916c86cd-3558-4672-829a-105c62985ab2

The linked current 4TU terms were not independently retrievable in this audit. No unconditional redistribution authorization is claimed. The deck, tar archive and geological includes are excluded from this companion. Obtain the inputs independently, review their applicable terms and cite their authors before any future authorized physical replay. Project-generated parameters, extracts and code have a separate license boundary.
