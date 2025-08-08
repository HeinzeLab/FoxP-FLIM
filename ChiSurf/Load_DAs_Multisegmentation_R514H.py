initial_values = {
    'xL1': 0.863,  # Xl1 - xl2 & tL1 - tL2 are your donor reference lifetimes
    'xL2': 0.137,
    'tL1': 2.6,
    'tL2': 1.23,
    'R(G,1)': 66.1,  # R(G,1) is the dimer distance
    'R(G,2)': 34.2,  # R(G,2) is the oligomer distance
    's(G,1)': 12,
    's(G,2)': 1,
    'DOnly': 0.7,
    't0' : 2.6,
    'sc' : 0.02,  # Light scatter (observed variability in xG,2 correlated with sc)
    'lb' : 20  # IRF offset
    
}

def add_lifetimes(fits):
    # Add lifetimes to Donly lifetime section
    number_of_lifetimes = 2
    for fit in fits:
        for _ in range(number_of_lifetimes - 1):
            for f in fit:
               f.model.lifetimes.append()
        fit.update()
        
def add_Gaussians(fits):
    # Add distance in Gaussian model
    number_of_Gaussians = 2
    for fit in fits:
        for _ in range(number_of_Gaussians - 1):
            for f in fit:
               f.model.gaussians.append()
        fit.update()
        
def setup_parameter(fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5):
    # Set initial lifetimes & fix the lifetimes to the obtained DOnly lifetimes
    for fit in [fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5]:
        fit.model.parameters_all_dict['xL1'].value = initial_values['xL1']
        fit.model.parameters_all_dict['xL2'].value = initial_values['xL2']
        fit.model.parameters_all_dict['tL1'].value = initial_values['tL1']
        fit.model.parameters_all_dict['tL2'].value = initial_values['tL2']
        fit.model.parameters_all_dict['R(G,1)'].value = initial_values['R(G,1)']
        fit.model.parameters_all_dict['s(G,1)'].value = initial_values['s(G,1)']
        fit.model.parameters_all_dict['R(G,2)'].value = initial_values['R(G,2)']
        fit.model.parameters_all_dict['s(G,2)'].value = initial_values['s(G,2)']
        fit.model.parameters_all_dict['DOnly'].value = initial_values['DOnly']
        fit.model.parameters_all_dict['t0'].value = initial_values['t0']
        fit.model.parameters_all_dict['lb'].value = initial_values['lb']
        fit.model.parameters_all_dict['sc'].value = initial_values['sc']
        
        fit.model.parameters_all_dict['xL1'].fixed = True
        fit.model.parameters_all_dict['xL2'].fixed = True
        fit.model.parameters_all_dict['tL1'].fixed = True
        fit.model.parameters_all_dict['tL2'].fixed = True
        fit.model.parameters_all_dict['R(G,1)'].fixed = True
        fit.model.parameters_all_dict['s(G,1)'].fixed = False
        fit.model.parameters_all_dict['s(G,2)'].fixed = True
        fit.model.parameters_all_dict['t0'].fixed = True
        fit.model.parameters_all_dict['lb'].fixed = True
        
    
def change_irf(
    fit,    # mfm.fitting.fit.Fit with fit.model = mfm.fitting.models.tcspc.tcspc.LifetimeModelWidget
    irf # irf data set in mfm.data_sets
):
    irf_name = irf.name
    for f in fit[fit._current_fit:]:
        f.model.convolve._irf = mfm.curve.DataCurve(x=irf.x, y=irf.y)
    for f in fit[fit._current_fit:]:
        f.model.convolve.lineEdit.setText(irf_name)
    fit.update()
    
def setup_irf(
    fit_lt, fn_irf,
):
    cs.add_dataset(filename=fn_irf)
    irf = mfm.data_sets[-1]
    # Change IRFs of lifetime fits
    change_irf(fit_lt, irf)
    
def create_Gaussian_fits(
    fn_DA1 = '//HC1008/AG_Heinze/DATA/ZeissLSM980/Picoquant/2022/20220125_FLIMexp_MF_RL/export_20220125_FLIMexp_0119_MF_RL/Curve_export/Fit/Donor_WT_eGFP_10.txt',
    fn_DA2 = '//HC1008/AG_Heinze/DATA/ZeissLSM980/Picoquant/2022/20220125_FLIMexp_MF_RL/export_20220125_FLIMexp_0119_MF_RL/Curve_export/Fit/Donor_WT_eGFP_14.txt',
    fn_DA3 = '//HC1008/AG_Heinze/DATA/ZeissLSM980/Picoquant/2022/20220125_FLIMexp_MF_RL/export_20220125_FLIMexp_0119_MF_RL/Curve_export/Fit/Donor_WT_eGFP_16.txt',
    fn_DA4 = '//HC1008/AG_Heinze/DATA/ZeissLSM980/Picoquant/2022/20220125_FLIMexp_MF_RL/export_20220125_FLIMexp_0119_MF_RL/Curve_export/Fit/Donor_WT_eGFP_18.txt',
    fn_DA5 = '//HC1008/AG_Heinze/DATA/ZeissLSM980/Picoquant/2022/20220125_FLIMexp_MF_RL/export_20220125_FLIMexp_0119_MF_RL/Curve_export/Fit/Donor_WT_eGFP_20.txt',
    cs_setup = 'CSV/PQ/IBH',
    cs_setup_dt = 0.02,
    cs_setup_rep_rate = 20.0
):
    
    cs.current_setup = cs_setup
    cs.current_setup.dt = cs_setup_dt
    cs.current_setup.rep_rate = cs_setup_rep_rate
    
    # Add data sets
    cs.add_dataset(filename=fn_DA1)
    cs.add_dataset(filename=fn_DA2)
    cs.add_dataset(filename=fn_DA3)
    cs.add_dataset(filename=fn_DA4)
    cs.add_dataset(filename=fn_DA5)
    
    # Create Gaussian fits for added data sets
    nr_fits = len(mfm.data_sets)
    cs.add_fit(model_name='FRET: FD (Gaussian)', dataset_idx=[nr_fits - 5, nr_fits - 4, nr_fits - 3, nr_fits - 2, nr_fits - 1])
    fit_DA1 = mfm.fits[-5]
    fit_DA2 = mfm.fits[-4]
    fit_DA3 = mfm.fits[-3]
    fit_DA4 = mfm.fits[-2]
    fit_DA5 = mfm.fits[-1]
    
    # Create Global fit and add Gaussian fits
    try:
        cs.add_fit(model_name='Global fit', dataset_idx=[0])
    except Exception:
        # creating a global fit throws an error that can be ignored:
        # chi2 cannot be calculated when the fit is created as there 
        # is no data loaded yet.
        pass    
    global_fit = mfm.fits[-1]
    global_fit.model.append_fit(fit_DA1)
    global_fit.model.append_fit(fit_DA2)
    global_fit.model.append_fit(fit_DA3)
    global_fit.model.append_fit(fit_DA4)
    global_fit.model.append_fit(fit_DA5)
    
    return fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5, global_fit

def link_to_first(master, dependent):
    # Link the distribution width sigma for all datasets
    dependent.model.parameters_all_dict['s(G,1)'].link = master.model.parameters_all_dict['s(G,1)']
    dependent.model.parameters_all_dict['R(G,2)'].link = master.model.parameters_all_dict['R(G,2)']
    dependent.model.parameters_all_dict['sc'].link = master.model.parameters_all_dict['sc']

# Define data sets  
sample_name = 'E:/FoxP_FRET/khm_20240308_FoxP/FoxP1-R514H-FRET_1-5/Multisegmentation/FoxP1-R514H-FRET_1-5_42_ROI3_'
fn_irf = 'E:/FoxP_FRET/khm_20240308_FoxP/IRF_green_jordi.txt'
fn_DA1 = sample_name + 'high_green.txt'
fn_DA2 = sample_name + 'mid_green.txt'
fn_DA3 = sample_name + 'low_green.txt'
fn_DA4 = sample_name + 'highNB_green.txt'
fn_DA5 = sample_name + 'lowNB_green.txt'

cs.current_setup = 'CSV/PQ/IBH'
cs.current_setup.dt = 0.02
cs.current_setup.rep_rate = 20.0  # For the donor laser!
cs.current_setup.is_jordi = True

fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5, global_fit = create_Gaussian_fits(fn_DA1, fn_DA2, fn_DA3, fn_DA4, fn_DA5)

add_lifetimes([fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5])
add_Gaussians([fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5])
setup_parameter(fit_DA1, fit_DA2, fit_DA3, fit_DA4, fit_DA5)

link_to_first(fit_DA1, fit_DA2)
link_to_first(fit_DA1, fit_DA3)
link_to_first(fit_DA1, fit_DA4)
link_to_first(fit_DA1, fit_DA5)

setup_irf(fit_DA1, fn_irf)
setup_irf(fit_DA2, fn_irf)
setup_irf(fit_DA3, fn_irf)
setup_irf(fit_DA4, fn_irf)
setup_irf(fit_DA5, fn_irf)

