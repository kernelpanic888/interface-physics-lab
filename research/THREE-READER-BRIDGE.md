# Three-reader bridge / Стыковка трёх ридеров
2026-12-07 · v0.16.0 · A. A. Salkutsan

## Research programme / Исследовательская программа

1. [TMI / Теория Многообразия Интерфейсов](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/theory-of-manifold-interfaces/#invariants): formal admissible transitions, composition and relation preservation. Canonical TMI [v0.4](https://doi.org/10.5281/zenodo.24454162), mathematical abstraction [v1.2](https://doi.org/10.5281/zenodo.24453736).
2. [Interface Physics Lab / В поисках физики интерфейса](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/interface-physics-lab/#ipd190-checkpoint): observational inference of known physical edges at different nominal coupling settings, IPD-01–190.
3. [The Interface Principle / Принцип интерфейса](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/interface-principle/): prediction and approximate preservation under repeated operations, FIP-01–118.

## Explicit connections

| TMI concept | Empirical or operational question | Evidence and boundary |
|---|---|---|
| τ ⊆ B: realised transitions within admissible relations | Which known connections can be inferred from recorded trajectories? | IPD-190: strict profile on 19/20 original layouts; topology channel map remains assumed. Physical coupling is not identical to a formal TMI relation. |
| Relation preservation is distinct from distinguishability | Can existing edges become difficult to recognise? | IPD-179: similar model trough at K=.20 under controlled assumptions, not at the nominated original anchor .06. IPD-184: independent star shows 1/14 troughs under conditional hub 1; 1–7/14 across six fixed mappings. Fourteen of 28 groups support all states. |
| Composition of relations and intermediate witnesses | Can an indirect path mimic a direct edge in observations? | Observational edge scores cannot establish direct physical influence without intervention. Formal composability supplies questions, not physical identification. |
| Preservation and recovery are separate conditions | Can repeat interaction predict observable or nearly invariant quantities? | FIP-15: incidence balance follows from reciprocal local transfer; conserved totals cannot uniquely recover cycle currents. FIP-114–118: finite-pulse sensitivity and held-delay forecasting are conditional, with competing explanations and prior established physics. |
| Explicit testability and baseline comparison | Can TMI-inspired features improve predictions on unseen layouts? | IPD-187/190: early state improves MAE .05182→.04804; adding spatial terms worsens to .04961; 7/8 degree-stratified controls outperform observed-label spatial model. R17 missed. |

Mathematical observation: a state relation preserved by a map need not preserve distinctions (for example a constant map with a universal relation). One may model the observation of physical states by a separate measurement map and quantify recoverability of a target label using held-out discrimination. Equality or proximity of observable distributions for different labels is a limitation of that observation, not proof that their interactions are absent. This bridge is a proposed modelling correspondence; it is not a theorem that the IPD metric equals a TMI invariant.

## Русское резюме

ТМИ задаёт формальный язык допустимых переходов, композиции и сохранения отношений. IPD исследует наблюдаемость известных физических соединений по сигналам. FIP исследует прогноз отклика и приближённое сохранение структур при повторении операций.

Сохранение структуры не гарантирует сохранения различимости. Из существования физической связи нельзя автоматически вывести её наблюдаемость выбранным измерением. И наоборот, различимость не устанавливает прямую причинную связь. Сохранённая суммарная величина также не определяет однозначно локальные потоки. Эти утверждения различного уровня: формальные следствия при явных посылках, экспериментальные результаты в отдельных наборах и предложенное соответствие между ними.

IPD-190: 19/20 исходных графов; независимая звезда не даёт устойчивого воспроизведения (1/14 при условном назначении центра, диапазон 1–7/14 по фиксированным вариантам). Прогноз по сигналу улучшен, но пространственные признаки не перенеслись; причина на физических установках не установлена. FIP: прогнозы и балансы условны, в частности эффект конечной длительности импульса имеет известные физические основания, а конкретную поправку предстоит различить экспериментально.

## Next discriminating tests / Следующие проверки

- IPD-170: verify physical channel-to-node mapping and calibrated gains; experimentally control history and nonlinear relaxation.
- FIP-117: independent commanded pulse-duration/envelope intervention to discriminate timing models.
- Freeze observation map, target labels, admissible transitions, metrics and simple baselines before new data. A negative transfer result is retained; no universal principle is claimed.

Source reports: [IPD-170](../experiments/IPD-170/PHYSICAL-INTERVENTION-PROTOCOL.md), [IPD-179](../experiments/IPD-179/RESULT.md), [IPD-184](../experiments/IPD-184/RESULT.md), [IPD-187](../experiments/IPD-187/RESULT.md), [IPD-190](../experiments/IPD-190/RESULT.md), [FIP-15](fip/FIP-15-local-transfer.md); FIP-114–118 files in [research/fip](fip/). Original oscillator data: [Zenodo 3521009](https://doi.org/10.5281/zenodo.3521009), independent star: [Zenodo 14146078](https://doi.org/10.5281/zenodo.14146078). Prior finite-pulse literature: [DOI 10.1088/1367-2630/aaa37c](https://doi.org/10.1088/1367-2630/aaa37c).
