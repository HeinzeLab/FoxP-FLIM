initial_values = {
    'xL1': 0.835,  # Xl1 - xl2 & tL1 - tL2 are your donor reference lifetimes
    'xL2': 0.165,
    'tL1': 2.68,
    'tL2': 1.43,
    'R(G,1)': 63.4,  # R(G,1) is the dimer distance
    'DOnly': 0.7,
    't0' : 2.6,
    'sc' : 0.02,
    'lb' : 20.0  # IRF offset
}

def add_lifetimes(fits):
    # Add lifetimes to Donly lifetime section
    number_of_lifetimes = 2
    for fit in fits:
        cs.current_fit = chisurf.fits[fit.fit_idx]
        chisurf.macros.model.add_component('donor')
    fit.update()
        
def add_Gaussians(fits):
    # Add distance in Gaussian model
    number_of_Gaussians = 1
    for fit in fits:
        for _ in range(number_of_Gaussians - 1):
            for f in fit:
                cs.current_fit = chisurf.fits[fit.fit_idx]
                f.model.gaussians.append()
                f.model.update()
        fit.update()
        
def setup_parameter(fit_DA1, fit_DA2):
    # Set initial lifetimes & fix the lifetimes to the obtained DOnly lifetimes
    for fit in [fit_DA1, fit_DA2]:
        cs.current_fit = chisurf.fits[fit.fit_idx]
        cs.current_fit.model.parameters_all_dict['xL1'].value = initial_values['xL1']
        cs.current_fit.model.parameters_all_dict['xL2'].value = initial_values['xL2']
        cs.current_fit.model.parameters_all_dict['tL1'].value = initial_values['tL1']
        cs.current_fit.model.parameters_all_dict['tL2'].value = initial_values['tL2']
        cs.current_fit.model.parameters_all_dict['R(G,1)'].value = initial_values['R(G,1)']
        cs.current_fit.model.parameters_all_dict['xDOnly'].value = initial_values['DOnly']
        cs.current_fit.model.parameters_all_dict['t0'].value = initial_values['t0']
        cs.current_fit.model.parameters_all_dict['sc'].value = initial_values['sc']
        
        cs.current_fit.model.parameters_all_dict['xL1'].fixed = True
        cs.current_fit.model.parameters_all_dict['xL2'].fixed = True
        cs.current_fit.model.parameters_all_dict['tL1'].fixed = True
        cs.current_fit.model.parameters_all_dict['tL2'].fixed = True
        cs.current_fit.model.parameters_all_dict['R(G,1)'].fixed = True
        cs.current_fit.model.parameters_all_dict['t0'].fixed = True

        cs.current_fit.model.parameters_all_dict['lb'].fixed = False
        cs.current_fit.model.parameters_all_dict['lb'].value = initial_values['lb']
        cs.current_fit.model.parameters_all_dict['lb'].fixed = True
        fit.model.update()
        fit.update()

def setup_irf(
    fit_lt, fn_irf,
):
    chisurf.macros.add_dataset(filename=fn_irf)
    irf = chisurf.data.chisurf.imported_datasets[-1]
    # Change IRFs of lifetime fits
    change_irf(fit_lt, irf)

def change_irf(
    fit,    # mfm.fitting.fit.Fit with fit.model = mfm.fitting.models.tcspc.tcspc.LifetimeModelWidget
    irf # irf data set in mfm.data_sets
):
    irf_name = irf.name
    for f in fit[fit.selected_fit_index:]:
        f.model.convolve._irf = chisurf.data.DataCurve(x=irf.x, y=irf.y)
    for f in fit[fit.selected_fit_index:]:
        f.model.convolve.lineEdit.setText(irf_name)
    fit.update()

def create_Gaussian_fits(
    fn_DA1 = 'Y:/Katherina/2025_FrontMolBio/Manuals/ExampleData/GlobalDA/low_FRET_1-5_76_ROI1.txt',
    fn_DA2 = 'Y:/Katherina/2025_FrontMolBio/Manuals/ExampleData/GlobalDA/low_FRET_1-5_76_ROI1.txt'
):
    cs.current_experiment = 'TCSPC'
    cs.current_setup = 'TXT/CSV'
    cs.current_setup.is_jordi = True
    cs.current_setup.dt = 0.02
    cs.current_setup.rep_rate = 20.0
    
    # Add data sets
    chisurf.macros.add_dataset(filename=fn_DA1)
    chisurf.macros.add_dataset(filename=fn_DA2)
    
    # Create Gaussian fits for added data sets
    nr_fits = len(chisurf.data.chisurf.imported_datasets)
    chisurf.macros.add_fit(model_name='FRET: FD (Gaussian)', dataset_indices=[nr_fits - 2, nr_fits - 1])
    fit_DA1 = chisurf.fits[-2]
    fit_DA2 = chisurf.fits[-1]
    
    # Create Global fit and add Gaussian fits
    try:
        chisurf.macros.add_fit(model_name='Global fit', dataset_indices=[0])
    except Exception:
        # creating a global fit throws an error that can be ignored:
        # chi2 cannot be calculated when the fit is created as there 
        # is no data loaded yet.
        pass    
    global_fit = chisurf.fits[-1]
    global_fit.model.append_fit(fit_DA1)
    global_fit.model.append_fit(fit_DA2)
    
    return fit_DA1, fit_DA2, global_fit

def link_to_first(master, dependent):
    # Link the distribution width sigma for all datasets
    dependent.model.parameters_all_dict['s(G,1)'].link = master.model.parameters_all_dict['s(G,1)']
    dependent.model.parameters_all_dict['sc'].link = master.model.parameters_all_dict['sc']

# Define data sets  
sample_name = 'E:/Users/FoxP_FRET/khm_20231201_FoxP/ZIP-FKH_1-1/Multisegmentation/ZIP-FKH_1-1_16_ROI1_'
fn_irf = 'E:/Users/FoxP_FRET/khm_20231201_FoxP/IRF_green_jordi.txt'
fn_DA1 = sample_name + 'highNB_green.txt'
fn_DA2 = sample_name + 'lowNB_green.txt'

cs.current_experiment = 'TCSPC'  
cs.current_setup = 'TXT/CSV'
cs.current_setup.is_jordi = True
cs.current_setup.use_header = False
cs.current_setup.matrix_columns = []
cs.current_setup.g_factor = 0.950000
cs.current_setup.polarization = 'vm'
cs.current_setup.rep_rate = 20.0
cs.current_setup.rebin = (1, 1)
cs.current_setup.dt = 0.02

fit_DA1, fit_DA2, global_fit = create_Gaussian_fits(fn_DA1, fn_DA2)

add_lifetimes([fit_DA1, fit_DA2])
add_Gaussians([fit_DA1, fit_DA2])
setup_parameter(fit_DA1, fit_DA2)

link_to_first(fit_DA1, fit_DA2)

setup_irf(fit_DA1, fn_irf)
setup_irf(fit_DA2, fn_irf)


