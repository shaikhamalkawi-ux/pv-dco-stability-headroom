"""R9R1 additive review: original spectrum untouched, separate conditional ideal SPWM screen."""
import math
import numpy as np
from evaluate_orbit_profile import evaluate as evaluate_r8, build
from run_r5 import geq
SPWM_REVIEW_BAND=1e-8

def screen_modulation(m):
    if not math.isfinite(m) or m<0: return 'HOLD_SPWM_NUMERICAL'
    if m>1+SPWM_REVIEW_BAND:return 'REVIEW_SPWM_LINEAR_LIMIT_EXCEEDED'
    if m>=1-SPWM_REVIEW_BAND:return 'REVIEW_SPWM_LINEAR_LIMIT_NEAR'
    return 'WITHIN_IDEAL_SPWM_EQUILIBRIUM_LIMIT_ONLY'

def equilibrium_voltage_screen(req):
    """Balanced peak dq, 50-Hz synchronous equilibrium, no zero-sequence injection.
    At equilibrium di_d/dt=di_q/dt=dtheta/dt=0. This is a necessary
    voltage-amplitude check for ideal sinusoidal PWM, not a device or transient test.
    """
    G=np.asarray(req['irradiance_Wm2'],dtype=float)
    fam,_=build(np.sort(G,axis=1)); c,g=geq(fam.c,fam.gg,req['mode'],float(req['xg_pu']))
    i=complex(g[-2],g[-1]);vdc=float(g[1]); vpcc=c.Vs_mag*np.exp(-1j*g[-3])+(c.Rg+1j*c.Xg)*i
    vc=vpcc+(c.Rf+1j*2*math.pi*c.f*c.Lf)*i
    if not (np.isfinite([vdc,vc.real,vc.imag]).all() and vdc>0):raise ValueError('Nonfinite or nonpositive equilibrium voltage')
    m=float(2*abs(vc)/vdc);status=screen_modulation(m)
    return dict(status=status,assumed_modulation='ideal linear sinusoidal PWM, balanced fundamental, no zero-sequence injection',frequency_Hz=c.f,dc_voltage_V=vdc,pcc_peak_dq_V=[float(vpcc.real),float(vpcc.imag)],current_peak_dq_A=[float(i.real),float(i.imag)],converter_peak_dq_V=[float(vc.real),float(vc.imag)],converter_phase_peak_V=float(abs(vc)),linear_SPWM_phase_peak_limit_V=vdc/2,required_SPWM_modulation_index=m,SPWM_headroom_fraction=1-m,screen_band=SPWM_REVIEW_BAND,scope='Equilibrium-only voltage-amplitude screen under assumed SPWM; does not establish feasibility for other modulation, saturation, current limits, thermal constraints, transients or electrical-plant stability. The ideal averaged model is unchanged.')

def evaluate(req):
    z=evaluate_r8(req)
    if z.get('status')!='NUMERIC_REFERENCE_ONLY':return z
    s=equilibrium_voltage_screen(req);z['equilibrium_SPWM_screen']=s
    z['original_R8_action']=z['action']
    labels=[z['reference_label'],z['original_order_CM45_label'],z['canonical_CM45_label']]
    z['ordered_ROM_agrees']=labels[0]==labels[1] if all(x.startswith('NUMERIC_') for x in labels[:2]) else None
    z['canonical_ROM_agrees']=labels[0]==labels[2] if all(x.startswith('NUMERIC_') for x in [labels[0],labels[2]]) else None
    if s['status'].startswith(('HOLD','REVIEW')):z['action']=s['status']
    elif any(x.startswith(('HOLD','REVIEW')) for x in labels):z['action']='REVIEW_NEAR_BOUNDARY_OR_NUMERICAL_FAILURE'
    elif not z['ordered_ROM_agrees'] or not z['canonical_ROM_agrees']:z['action']='REVIEW_ROM_DISAGREEMENT'
    else:z['action']='REFERENCE_RELATIVE_AGREEMENT_AT_THIS_POINT_ONLY'
    z['scope']+=' SPWM screen is a separate equilibrium diagnostic only; spectral labels are not altered or physical admission.'
    return z
