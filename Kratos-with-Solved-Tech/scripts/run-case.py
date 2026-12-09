#!/usr/bin/env python3
"""Run one selected Kratos temperature trajectory with AMGCL or LinglongAMG."""
import argparse
import csv
import hashlib
import importlib.util
import inspect
import json
import os
from pathlib import Path
import resource
import sys
import tempfile
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
CASES = ['basic_heat_steady','basic_transport_bdf','source_term_diffusion','source_term_convection']
ROUTES = ['cpu_gmres_amg','a100_linglong_gmres_amg']
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('case', choices=CASES)
parser.add_argument('route', choices=ROUTES)
parser.add_argument('--output', type=Path, required=True)
parser.add_argument('--mesh-mode', choices=['coarse','refined'], default='refined')
parser.add_argument('--mesh-dir', type=Path, default=ROOT/'work/meshes')
parser.add_argument('--threads', type=int, default=int(os.environ.get('OMP_NUM_THREADS','20')))
parser.add_argument('--bind-physical-cores', action='store_true')
parser.add_argument('--verify-native', action='store_true', help='Additionally compare the CPU solution with Kratos AMGCLSolver')
args = parser.parse_args()
if args.threads < 1:
    parser.error('--threads must be positive')
if args.verify_native and args.route != 'cpu_gmres_amg':
    parser.error('--verify-native is a CPU interface check')
destination = args.output.resolve()
destination.mkdir(parents=True, exist_ok=False)
os.environ['OMP_NUM_THREADS'] = str(args.threads)
for key,value in {'OMP_PLACES':'cores','OMP_PROC_BIND':'spread','OMP_DYNAMIC':'false',
                  'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}.items():
    os.environ.setdefault(key,value)
if args.bind_physical_cores:
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
        key = ((topology/'physical_package_id').read_text().strip(), (topology/'core_id').read_text().strip())
        cores.setdefault(key,cpu)
    if len(cores) < args.threads:
        raise RuntimeError(f'Only {len(cores)} physical cores are available for {args.threads} threads')
    os.sched_setaffinity(0,list(cores.values())[:args.threads])
if args.verify_native:
    os.environ['KRATOS_VERIFY_NATIVE'] = '1'
else:
    os.environ.pop('KRATOS_VERIFY_NATIVE',None)
if args.route == 'a100_linglong_gmres_amg':
    if 'LINGLONGAMG_LIBRARY' not in os.environ:
        sdk = os.environ.get('LINGLONGAMG_ROOT')
        if not sdk:
            raise RuntimeError('Set LINGLONGAMG_ROOT or LINGLONGAMG_LIBRARY')
        os.environ['LINGLONGAMG_LIBRARY'] = str(Path(sdk)/'lib/liblinglongamg.so')
    os.environ.setdefault('LINGLONGAMG_CONFIG',str(ROOT/'examples/common/linglong_gmres_amg.json'))

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.ConvectionDiffusionApplication
from KratosMultiphysics import python_linear_solver_factory as factory
from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
sys.path.insert(0,str(ROOT/'adapter'))
from bridge_loader import bridge, target as adapter_path

def read(path):
    return json.loads(path.read_text())
def write(path,value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

folder = ROOT/'examples'/args.case
selected = read(folder/'case.json')
parameters = read(folder/'ProjectParameters.json')
cpu_settings = read(ROOT/'examples/common/cpu_gmres_amg.json')
mesh_manifest = read(ROOT/'examples/common/mesh-manifest.json')[selected['mesh']]
mesh = (ROOT/'examples/common'/f'{selected["mesh"]}.mdpa' if args.mesh_mode == 'coarse'
        else args.mesh_dir.resolve()/f'{selected["mesh"]}.mdpa')
if not mesh.is_file():
    raise FileNotFoundError(f'Generate the mesh with scripts/prepare-mesh.py: {mesh}')
expected_hash = mesh_manifest['source_sha256' if args.mesh_mode == 'coarse' else 'refined_sha256']
if sha(mesh) != expected_hash:
    raise RuntimeError(f'Mesh differs from the pinned input: {mesh}')
settings = parameters['solver_settings']
settings['model_import_settings'].update(input_filename=str(mesh.with_suffix('')),skip_timer=True)
settings['material_import_settings']['materials_filename'] = str(ROOT/settings['material_import_settings']['materials_filename'])
parameters['output_processes'] = {}

def patch_settings(value):
    if isinstance(value,dict):
        if 'linear_solver_settings' in value:
            value['linear_solver_settings'] = dict(cpu_settings)
        for child in value.values():
            patch_settings(child)
    elif isinstance(value,list):
        for child in value:
            patch_settings(child)
patch_settings(parameters)

def construct(_settings):
    label = ' / '.join(f'{Path(f.filename).stem}.{f.function}' for f in inspect.stack()[1:7])
    return bridge.BenchSolver(args.route,json.dumps(cpu_settings),label)
factory.ConstructSolver = construct
KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
analysis_type = ConvectionDiffusionAnalysis
arguments = ()
if 'source_term_test' in selected:
    driver_path = ROOT/'examples/common/source_term_test.py'
    spec = importlib.util.spec_from_file_location('kratos_source_term_driver',driver_path)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    test_config = driver.TestCaseConfiguration()
    for key,value in selected['source_term_test'].items():
        setattr(test_config,key,value)
    analysis_type = driver.SourceTermTestConvectionDiffusionAnalysis
    arguments = (test_config,)

steps = []
class MeasuredAnalysis(analysis_type):
    def KeepAdvancingSolutionLoop(self):
        return super().KeepAdvancingSolutionLoop() and len(steps) < selected['steps']
    def InitializeSolutionStep(self):
        bridge.set_context(len(steps)+1,self.time)
        super().InitializeSolutionStep()
    def SolveSolutionStep(self):
        result = super().SolveSolutionStep()
        if result is False:
            raise RuntimeError('The application nonlinear iteration did not converge')
        return result
    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        info = self._GetSolver().GetComputingModelPart().ProcessInfo
        steps.append({'step':int(info[KM.STEP]),'physical_time':float(info[KM.TIME]),'dt':float(info[KM.DELTA_TIME])})

model = KM.Model()
failure = None
result = {'case':args.case,'route':args.route,'mesh_mode':args.mesh_mode,'threads':args.threads,
          'adapter_sha256':sha(adapter_path),'mesh_sha256':expected_hash,
          'input_sha256':sha(folder/'ProjectParameters.json')}
if hasattr(os,'sched_getaffinity'):
    result['cpu_affinity'] = sorted(os.sched_getaffinity(0))
started = time.perf_counter()
try:
    with tempfile.TemporaryDirectory(prefix='kratos-linglong-') as scratch:
        previous = Path.cwd()
        try:
            os.chdir(scratch)
            simulation = MeasuredAnalysis(model,KM.Parameters(json.dumps(parameters)),*arguments)
            stamp = time.perf_counter();simulation.Initialize();result['initialization_s'] = time.perf_counter()-stamp
            stamp = time.perf_counter();simulation.RunSolutionLoop();result['solution_loop_wall_s'] = time.perf_counter()-stamp
            stamp = time.perf_counter();simulation.Finalize();result['finalization_s'] = time.perf_counter()-stamp
        finally:
            os.chdir(previous)
except Exception:
    failure = traceback.format_exc()
result['application_wall_before_output_s'] = time.perf_counter()-started
records = json.loads(bridge.records_json())
write(destination/'solves.json',records);write(destination/'steps.json',steps)
write(destination/'effective_parameters.json',parameters)
if records:
    fields = list(dict.fromkeys(key for row in records for key in row))
    with (destination/'solves.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
        writer.writerows({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in row.items()} for row in records)
result.update(requests=len(records),physical_steps=len(steps),
              setup_s=sum(r['setup_s'] for r in records),solve_s=sum(r['solve_s'] for r in records),
              full_s=sum(r['full_s'] for r in records),peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
result['status'] = 'PASS' if failure is None and len(steps)==selected['steps'] and records and all(r['status']=='PASS' for r in records) else 'FAIL'
if failure:
    result['error'] = failure
if result['status']=='PASS':
    try:
        part = model.GetModelPart(selected['model_part'])
        fields = [name for name in ['TEMPERATURE','VELOCITY'] if part.HasNodalSolutionStepVariable(KM.KratosGlobals.GetVariable(name))]
        output = destination/'final_fields';output.mkdir()
        KM.VtkOutput(part,KM.Parameters(json.dumps({'file_format':'binary','output_path':str(output),
            'save_output_files_in_folder':True,'nodal_solution_step_data_variables':fields}))).PrintOutput()
        values = {'node_ids':np.array([n.Id for n in part.Nodes],dtype=np.int64)}
        for name in fields:
            variable = KM.KratosGlobals.GetVariable(name)
            values[name] = np.array([list(n.GetSolutionStepValue(variable)) if name=='VELOCITY' else n.GetSolutionStepValue(variable) for n in part.Nodes],dtype=np.float64)
        np.savez_compressed(output/(selected['model_part']+'.npz'),**values)
        result['final_fields'] = {'nodes':part.NumberOfNodes(),'elements':part.NumberOfElements(),'variables':fields}
    except Exception:
        result['status'] = 'FIELD_EXPORT_FAILED';result['error'] = traceback.format_exc()
write(destination/'status.json',result)
if Path('/proc/self/maps').is_file():
    (destination/'loaded-maps.txt').write_text(Path('/proc/self/maps').read_text())
print(json.dumps(result,ensure_ascii=False),flush=True)
sys.exit(0 if result['status']=='PASS' else 1)
