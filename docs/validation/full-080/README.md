# Проверка PhyRust 0.8.0, 16 декабря 2026 г.

[Суммы входных FASTA](fasta.sha256) и [скрипт повторного запуска](../../../scripts/check_full_search.py). Скрипт проверяет каждую строку последнего прохода AUTO отдельным запуском того же движка с явной моделью. В разделах остальные модели берутся из итоговой конфигурации. Это тест согласованности поиска и вывода. Независимый пересчёт lnL проведён отдельно для приматов.

| Linux, два старта | Строк | Максимум абсолютного расхождения lnL |
|---|---:|---:|
| [Глобины, NNI](abglobin.fa.phyrust.stats) | 24 | 4,37 × 10⁻¹¹ |
| [Глобины, два AUTO, NNI](both.fa.phyrust.stats) | 48 | 4,98 × 10⁻¹¹ |
| [ДНК, AUTO и фиксированная модель, SPR](../panel-070/dna.txt) | 24 | 4,96 × 10⁻¹¹ |

Во всех 96 сравнениях k совпал. Абсолютное расхождение AIC, AICc и BIC не превышало 10⁻⁸. В проверке двух разделов на пяти последовательностях глобинов из 285 позиций [прямой порядок](both.txt) дал два прохода и 70 разных наборов моделей, [обратный](reverse.txt) — три прохода и 92 набора. В [обоих случаях](reverse.fa.phyrust.stats) выбраны WAG+G4 для первых 140 позиций и LG+G4 для остальных, lnL = −1701,5685803049. Одного примера недостаточно для вывода о независимости от порядка разделов.

```bash
python3 scripts/check_full_search.py bin/phyrust abglobin.fa
python3 scripts/check_full_search.py bin/phyrust abglobin.fa --partitions docs/validation/full-080/both.txt
python3 scripts/check_full_search.py bin/phyrust dna.fa --datatype nt --search SPR --partitions docs/validation/panel-070/dna.txt
bin/phyrust primates.fa --datatype aa --model PARTITIONED --partitions docs/validation/full-080/parts.txt --threads 4 --bootstrap 2
```

[Приматы](primates.fa.phyrust.stats), 7 последовательностей по 3331 позиции. В первом разделе из 1600 позиций BIC выбрал WAG+F+G4, во втором задана WAG+F+I+G4. Общий k = 11 + 20 + 21 = 52. Для одного старта NNI и двух повторов bootstrap получен lnL = −14771,8149531046. Расхождение с пересчётом по сохранённому дереву через SciPy в [panel7.py](../../../scripts/panel7.py) составило 1,46 × 10⁻¹¹. Проверены 24 значения BIC и наличие двух деревьев bootstrap. Точность восстановления истинной топологии на этих данных неизвестна.

## Проверка приложений

Linux x86-64 прошёл 642 теста pytest. В Rust прошли по 16 тестов в обычной конфигурации и с feature reference. Clippy завершился без предупреждений. [Проверка AppImage](linux-smoke.txt) включала PhyML-MPI. В Windows x64 прошли 634 теста pytest, семь пропущены из-за отсутствия mpiexec и один из-за проверки режима доступа POSIX. Получено предупреждение о locale.getdefaultlocale.

[Проверка Windows ZIP](windows-smoke.txt) выполнена в windows-office с библиотеками Microsoft MPI в PATH. Обе сборки проверены запуском четырёх движков через CLI, включая белковый AUTO-BIC с проверкой 24 строк, и открытием окна Qt в режиме offscreen. Интерактивные сценарии не проверялись. На глобинах при двух стартах NNI в одном потоке [движок из ZIP](windows.stats) и бинарный файл Linux дали одинаковые значения lnL для всех 24 моделей и идентичный файл Newick. Победитель BIC — WAG+G4. Проверка на одном наборе не гарантирует идентичности результатов для любых данных.
