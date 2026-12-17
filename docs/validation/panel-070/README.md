# Проверка PhyRust 0.7.0

Проверка завершена 16 декабря 2026 г. на Linux x86-64. [Протокол](protocol.md) и [контрольные суммы исходных файлов](inputs.sha256) зафиксированы до запусков. Использованы [chloroplast из phangorn](https://github.com/cran/phangorn/blob/1deb35d9618688613e0947eff6521e3334005f7c/data/chloroplast.RData) и [mtCDNApri.aa из PAML](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/examples/mtCDNA/mtCDNApri.aa). Обе эмпирические матрицы велики по числу позиций. Проверка на 100 таксонах выполнена на одном синтетическом наборе. [Суммы FASTA](fasta.sha256) включают симуляцию.

## Поиск и проверка правдоподобия

| Набор | Таксоны × позиции | Модель | lnL PhyRust | Время, с | Пик RSS, МиБ |
|---|---:|---|---:|---:|---:|
| [Хлоропласты](chloroplast-AUTO-BIC.stats) | 19 × 5144 | LG+I+G4 | −71850,055804 | 111,01 | 41,9 |
| [Приматы](primates-AUTO-BIC.stats) | 7 × 3331 | WAG+F+G4 | −14797,963317 | 1,78 | 9,5 |
| [Симуляция](sim-POISSON+G4.stats) | 100 × 500 | POISSON+G4 | −26014,550447 | 155,68 | 13,3 |

На эмпирических данных AUTO-BIC сравнил 24 варианта на фиксированном NJ-дереве, затем оптимизировал топологию и параметры победителя. Для отбора учитываются параметры конкретной модели. При итоговом расчёте добавляются 2T−3 длины ветвей. Этот быстрый условный отбор может дать иной результат, чем полный поиск под каждой моделью. Время измерено GNU time для одного запуска с шестью потоками, в том числе при параллельной работе других процессов.

[Полные результаты](results.csv) включают отдельные прогоны LG+F+I+G4. Для каждой оценки SciPy независимо рассчитывал переходные матрицы через матричную экспоненту, категории скоростей и вероятности по всем исходным позициям. Использованы экспортированные деревья и параметры. Наибольшее абсолютное отклонение lnL равно 6,70 × 10⁻¹⁰ при допуске 0,001. Для [синтетического дерева](sim-POISSON+G4.nwk) RF относительно исходной топологии равен 0, оценка α составила 0,801076 при заданном 0,8. Одна реализация не даёт оценки частоты восстановления.

### Дополнительное сравнение с IQ-TREE

После основного опыта IQ-TREE 2.4.0 самостоятельно искал топологию по моделям, выбранным PhyRust, с seed 42 и двумя потоками. Запуск на хлоропластах был прерван и завершён после возобновления из контрольной точки. [Расстояние RF](iq.csv) равно 0 для обоих выравниваний. Для приматов получено lnL −14797,9633, для хлоропластов −71850,0565. Абсолютное отличие от PhyRust в обоих случаях меньше 0,001. Истинные топологии неизвестны. Этот опыт проверял поиск на заданных моделях, независимый подбор моделей в IQ-TREE не проводился.

## Разделы и bootstrap

В [белковом файле](parts.txt) для первых 1600 позиций митохондриальных белков AUTO-BIC выбрал WAG+F+G4, для остальных 1731 позиции задана WAG+F+I+G4. При [общих длинах ветвей](parts.stats) сумма lnL равна −14771,814953. Отдельно проверены частоты каждого участка. При повторном запуске с [явно заданными моделями](fixed.txt) совпали байты дерева и двух bootstrap-реплик. Число реплик выбрано для технической проверки.

На [ДНК глобинов](dna.txt) из предыдущей серии AUTO-AICc выбрал GTR+G4 для первых двух позиций кодона. Для третьей задана TN93+F+I+G4, где эмпирические частоты уже входят в TN93. [Итоговый lnL](dna.stats) равен −3033,646315. Отклонение от суммы SciPy составило 5,91 × 10⁻¹¹. Оценка α третьей позиции достигла 49,9989 при верхней границе 50. Это ограничивает её интерпретацию. [Повторная проверка предыдущей серии](regression.csv) также прошла.

## Воспроизведение

Нужны Rust, Rscript, Python с NumPy, SciPy и Biopython, GNU time и IQ-TREE 2. В Bash из корня проекта с активированным окружением выполните

```bash
export OPENBLAS_NUM_THREADS=1
d=build/panel7
docs=docs/validation/panel-070
python scripts/build_phyrust.py
python scripts/panel7.py prepare "$d"
for name in primates chloroplast; do
    python scripts/panel7.py run "$d" "$name" AUTO-BIC
    python scripts/panel7.py run "$d" "$name" LG+F+I+G4
    model=$(sed -n 's/^model=//p' "$d/$name-AUTO-BIC.fa.phyrust.stats")
    bin/iqtree2 -s "$d/$name.fa" -m "$model" -T 2 -seed 42 --prefix "$d/iq-$name" -redo
done
python scripts/panel7.py iq "$d"
python scripts/panel7.py run "$d" sim POISSON+G4
for mode in parts fixed; do
    cp "$d/primates.fa" "$d/$mode.fa"
    /usr/bin/time -f '%e %M' -o "$d/$mode.cost" bin/phyrust "$d/$mode.fa" --model PARTITIONED --partitions "$docs/$mode.txt" --datatype aa --threads 6 --bootstrap 2
done
for ext in treefile boot; do cmp "$d/parts.fa.phyrust.$ext" "$d/fixed.fa.phyrust.$ext"; done
python scripts/panel7.py verify "$d"
```

Для дополнительной проверки ДНК после подготовки [серии 0.6.0](../panel-060/README.md) выполните

```bash
cp build/panel6/abglobin.nuc-JC69/input.fa "$d/dna.fa"
bin/phyrust "$d/dna.fa" --datatype nt --model PARTITIONED --partitions "$docs/dna.txt" --threads 4 --bootstrap 2
python scripts/panel7.py dna "$d"
```
