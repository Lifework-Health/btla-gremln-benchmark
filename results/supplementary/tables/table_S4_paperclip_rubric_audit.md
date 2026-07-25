# Table S4. Paperclip evidence rubric and audit protocol.

Table S4. Paperclip evidence rubric and audit protocol.

## Notes

Literature tiers are audited and human-reviewed annotations. They are not a formal evidence hierarchy and are not combined into a composite score. MSC denotes Musculin; mesenchymal stromal-cell papers fail the identity gate.

| Section | Item | Definition |
| --- | --- | --- |
| A. Retrieval | Software | Paperclip 0.6.2 |
| A. Retrieval | Query template | "<TF> TCR inhibition" |
| A. Retrieval | Results per candidate | Top ten |
| A. Retrieval | Candidates | 43 |
| A. Retrieval | Candidate-record rows | 430 |
| A. Retrieval | Unique papers | 318 |
| B. Identity gate | Symbol or name present | Required for eligibility |
| B. Identity gate | Correct HGNC entity | Required |
| B. Identity gate | Wrong-entity exclusion | Exclude if matched entity is not the candidate |
| B. Identity gate | Candidate-not-mentioned exclusion | Exclude if candidate is not mentioned |
| C. Tier strong | Operational definition | Direct causal primary evidence for TCR inhibition, inhibitory checkpoint response or TCR-linked anergy where relevant |
| C. Tier strong | Eligible study types | Primary experimental studies with direct manipulation |
| C. Tier strong | Causal requirement | Direct |
| C. Tier strong | T-cell and context requirement | T-cell or closely related immune context linked to TCR/checkpoint biology |
| C. Tier strong | Typical inclusion example | Candidate TF knockdown or overexpression alters TCR-driven inhibition phenotypes |
| C. Tier strong | Downgrade or exclusion reason | Indirect association only, wrong entity, non-T-cell context without clear transfer |
| C. Tier moderate | Operational definition | Credible primary or high-quality evidence supporting a TCR-inhibitory or checkpoint-linked role without full strong criteria |
| C. Tier moderate | Eligible study types | Primary studies and strong mechanistic papers |
| C. Tier moderate | Causal requirement | Direct or strongly supported mechanistic link |
| C. Tier moderate | T-cell and context requirement | T-cell or closely related immune context |
| C. Tier moderate | Typical inclusion example | Candidate regulates inhibitory receptors or anergy programmes with partial causal support |
| C. Tier moderate | Downgrade or exclusion reason | Associative only, weak phenotype link, entity uncertainty |
| C. Tier weak | Operational definition | Limited or indirect literature support after identity gating |
| C. Tier weak | Eligible study types | Primary or secondary sources with limited mechanistic depth |
| C. Tier weak | Causal requirement | Indirect permitted |
| C. Tier weak | T-cell and context requirement | Immune-relevant context preferred |
| C. Tier weak | Typical inclusion example | Candidate mentioned in TCR or exhaustion programmes without direct causal test |
| C. Tier weak | Downgrade or exclusion reason | Off-topic after identity gate |
| C. Tier none | Operational definition | No usable supporting literature after retrieval and identity gating |
| C. Tier none | Eligible study types | n/a |
| C. Tier none | Causal requirement | n/a |
| C. Tier none | T-cell and context requirement | n/a |
| C. Tier none | Typical inclusion example | No eligible papers or all papers fail identity/relevance gates |
| C. Tier none | Downgrade or exclusion reason | n/a |
| D. Audit | Judge model | Fixed Claude Opus 4.8 judge |
| D. Audit | Prompt | Versioned prompt with recorded SHA |
| D. Audit | Output | Structured JSON per paper judgement |
| D. Audit | Deterministic checks | Structure, excerpt and identifier checks |
| D. Audit | Biological rescoring | No deterministic biological rescoring |
| D. Audit | Human review | All final candidate-level tiers were human reviewed |
