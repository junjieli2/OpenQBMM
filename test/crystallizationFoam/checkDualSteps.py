#!/usr/bin/env python3
"""Check adaptive integration and restart of two crystal populations in one cell."""

import math
from pathlib import Path
import re
import shutil
import subprocess
import sys


here = Path(__file__).resolve().parent
models = here.parent / 'crystalAgglomerate'
work = Path(sys.argv[1])
moments = [f'moment.{k}.{p}' for p in ('singleCrystal', 'agglomerate')
           for k in range(6)]


def replace(path, pattern, value):
    text, count = re.subn(pattern, value, path.read_text(), flags=re.M | re.S)
    if count != 1:
        raise ValueError(f'{path}: expected one match for {pattern}')
    path.write_text(text)


def run(case, program, failure=None, args=()):
    result = subprocess.run([program, *args], cwd=case, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=60)
    if 'Failed to register:' in result.stdout:
        raise ValueError(f'{case}: duplicate object registration')
    if failure is None and result.returncode == 0:
        return
    if failure and result.returncode != 0 and failure in result.stdout:
        return
    raise RuntimeError(f'{case}: {program}\n{result.stdout[-1500:]}')


def prepare(name, model, dt, concentration, end=60, interval=30):
    case = work / name
    shutil.copytree(here / 'dissolutionCase', case)
    initial = case / '0'
    initial.mkdir()
    for field in ('p', 'U', 'T', 'C'):
        shutil.copy(case / '0.orig' / field, initial)
    for field in moments:
        shutil.copy(models / 'oneSize' / '0' / field, initial)
    for field in ('populationBalanceProperties',
                  'quadratureProperties.singleCrystal',
                  'quadratureProperties.agglomerate'):
        shutil.copy(models / model / 'constant' / field, case / 'constant')

    replace(initial / 'C', r'^internalField\s+[^;]+;',
            f'internalField uniform {concentration};')
    for key, value in [('endTime', end), ('deltaT', dt), ('writeInterval', interval)]:
        replace(case / 'system/controlDict', rf'^{key}\s+[^;]+;', f'{key} {value};')
    run(case, 'blockMesh')
    return case


def read(case, time, field):
    text = (case / str(time) / field).read_text()
    return float(re.search(r'internalField\s+uniform\s+([^;]+);', text)[1])


def check(case, time, field, expected, tolerance=1e-10):
    actual = read(case, time, field)
    if not math.isclose(actual, expected, rel_tol=tolerance):
        raise ValueError(f'{case}/{time}/{field}: {actual} vs {expected}')


def mass(case, time, rho):
    return read(case, time, 'C') + rho * (
        0.6 * read(case, time, 'moment.3.singleCrystal')
        + 0.4 * read(case, time, 'moment.3.agglomerate')
    )


# The first dissolution stage would leave no solvent. The accepted state
# must agree with that reached using a much smaller global time step.
coarse = prepare('dense', 'vanishing', 60, 60)
props = coarse / 'constant/populationBalanceProperties'
replace(props, r'rhoCrystal\s+2662;', 'rhoCrystal 6000;')
replace(props, r'^    aggregation\s+\{.*?^    \}', '')
for k in range(6):
    replace(coarse / '0' / moments[k], r'^internalField\s+[^;]+;',
            f'internalField uniform {6.8e11 * (1e-4)**k:.17g};')

fine = work / 'denseFine'
shutil.copytree(coarse, fine)
replace(fine / 'system/controlDict', r'^deltaT\s+60;', 'deltaT 0.1;')
for case in (coarse, fine):
    run(case, 'crystallizationFoam')
    if not math.isclose(mass(case, 60, 6000), mass(case, 0, 6000), rel_tol=1e-12):
        raise ValueError(f'{case}: dissolution changed the total mass')
if not 60 < read(fine, 60, 'C') < 1080:
    raise ValueError('Expected partial dissolution')
for field in ['C'] + moments:
    check(coarse, 60, field, read(fine, 60, field), 1e-7)

# Rejected trials respect the local step floor. Invalid initial data must
# still fail immediately, before any attempt to adjust the step.
replace(coarse / 'system/controlDict', 'latestTime;', 'startTime;')
replace(props, r'minLocalDt\s+[^;]+;', 'minLocalDt 0.1;')
run(coarse, 'crystallizationFoam', 'trial state is outside the domain')

replace(coarse / '0/C', 'internalField uniform 60;', 'internalField uniform 1080;')
run(coarse, 'crystallizationFoam', 'below the density of the solution')

# With only single-single aggregation the agglomerates cross smallM0
# between the first and second writes. Restart from the first write.
continuous = prepare('continuous', 'oneSize', 30, 140)
replace(continuous / 'constant/populationBalanceProperties',
        r'^    singleCrystal\n', '''    soluteExchange
    {
        rhoCrystal 2662;
        saturationModel { solutionSaturationModel K2SO4H2O; rhoSolution 1080; }
    }

    singleCrystal
''')
run(continuous, 'crystallizationFoam')
if not (0 < read(continuous, 30, 'moment.0.agglomerate') < 3e8
        < read(continuous, 60, 'moment.0.agglomerate')):
    raise ValueError('Expected agglomerates to cross smallM0 after restart')
restart = work / 'restartSmall'
shutil.copytree(continuous, restart, ignore=shutil.ignore_patterns('60'))
run(restart, 'crystallizationFoam')
for field in ['C', 'sigma'] + moments:
    check(restart, 60, field, read(continuous, 60, field))
if not math.isclose(mass(restart, 60, 2662), mass(continuous, 0, 2662),
                    rel_tol=1e-12):
    raise ValueError('Restart changed the total mass')
print('Passed dense dissolution and restart below smallM0')


def channel(name, tau, rate=1e6, history=''):
    field = f'supersaturationTimeField {history};' if history else ''
    return f'''
        {name}
        {{
            nucleationModel transientNucleation;
            A {rate};
            B 0;
            inductionTime {tau};
            nucleationSize 1e-6;
            agglomerateFraction 0.4;
            {field}
        }}
'''


def nucleating(name, channels):
    case = prepare(name, 'nucleatingBreaking', 1, 140, end=1, interval=1)
    for field in moments:
        replace(case / '0' / field, r'^internalField\s+[^;]+;', 'internalField uniform 0;')
    props = case / 'constant/populationBalanceProperties'
    replace(props, r'^    singleCrystal\s*\{.*?^    odeCoeffs', '''
    singleCrystal
    {
        shapeFactor 0.6;
        growth on;
        growthModel { growthModel constant; Cg 5e-7; }
    }
    agglomerate
    {
        shapeFactor 0.4;
        growth on;
        growthModel { growthModel constant; Cg 2.5e-7; }
    }
    nucleation
    {
''' + channels + '''    }
    odeCoeffs''')
    replace(props, r'ATol\s+[^;]+;', 'ATol 1e-8;')
    replace(props, r'RTol\s+[^;]+;', 'RTol 1e-4;')
    return case


# For constant rates the sizes after one second are distributed uniformly
# from the size at birth to that size plus one second of growth.
birth = nucleating('birth', channel('primary', 0))
run(birth, 'crystallizationFoam')
check(birth, 1, 'supersaturationTime', 1)
for pop, rate, size, growth in [('singleCrystal', 6e5, 1e-6, 5e-7),
                                ('agglomerate', 4e5, 1.5**(1/3)*1e-6, 2.5e-7)]:
    for k in range(6):
        exact = rate * ((size + growth)**(k+1) - size**(k+1)) / ((k+1) * growth)
        check(birth, 1, f'moment.{k}.{pop}', exact, 1e-4)

weak = nucleating('weak', channel('primary', 0, rate=1e-24))
run(weak, 'crystallizationFoam')
check(weak, 1, 'moment.0.singleCrystal', 6e-25)
check(weak, 1, 'moment.5.singleCrystal', 6e-55)

# Give the second model a distinct history and swap the dictionary order
# at restart. Both the clocks and the total number born must follow the names.
a, b = channel('first', 1), channel('second', 2)
dual = nucleating('twoClocks', a + b)
debug = ('-debug-switch', 'regIOobject=1')
run(dual, 'crystallizationFoam', args=debug)
for field in ('supersaturationTime.first', 'supersaturationTime.second'):
    check(dual, 1, field, 1)
replace(dual / '1/supersaturationTime.second', r'^internalField\s+[^;]+;',
        'internalField uniform 4;')
replace(dual / 'system/controlDict', r'^endTime 1;', 'endTime 2;')
replace(dual / 'constant/populationBalanceProperties', re.escape(a + b), b + a)
run(dual, 'crystallizationFoam', args=debug)
check(dual, 2, 'supersaturationTime.first', 2)
check(dual, 2, 'supersaturationTime.second', 5)
expected = 6e5 * sum(math.exp(-x) for x in (1, 2, 1/2, 2/5))
check(dual, 2, 'moment.0.singleCrystal', expected)

custom = nucleating('customClock', channel('first', 1, history='age'))
run(custom, 'crystallizationFoam')
check(custom, 1, 'age', 1)
conflict = nucleating('conflict', channel('first', 1, history='age')
                      + channel('second', 2, history='age'))
run(conflict, 'crystallizationFoam', 'distinct supersaturationTimeField', debug)
print('Passed nucleation from zero and independent induction histories')
