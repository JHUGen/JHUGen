import subprocess
import random
import math
# Couplings defined in each basis
VALID_COUPLINGS = {
    "eft_jhu": [
        "ghz1", "ghz1_prime2", "ghz2", "ghz4", "ghzgs2", "ghzgs4",
        "ghgsgs2", "ghgsgs4", "ghg2", "ghg4",
    ],
    "warsaw": [
        "cHbx", "cHD", "cHG", "cHW", "cHB", "cHWB",
        "tcHG", "tcHW", "tcHB", "tcHWB",
    ],
    "eft_hbasis": [
        "dCz", "Czz", "Czbx", "tCzz", "Cza", "tCza",
        "Caa", "tCaa", "Cgg", "tCgg",
    ],
    "amp_jhu": [
        "ghz1","ghz1_prime2","ghz2","ghz4",
        "ghw1","ghw1_prime2","ghw2","ghw4",
        "ghzgs1_prime2","ghzgs2","ghzgs4",
        "ghgsgs2","ghgsgs4","ghg2","ghg4",
    ],
    "hbasis": [
        "dCz", "Czz", "Czbx", "tCzz", "Cza", "tCza",
        "dCw","Cww","Cwbx","tCww",
        "Caa", "tCaa", "Cgg", "tCgg",
    ],
}

# Map each basis family to its EFT and amplitude-level variants
BASIS_VARIANTS = {
    "jhu": {"eft": "eft_jhu", "amp": "amp_jhu"},
    "hbasis": {"eft": "eft_hbasis", "amp": "hbasis"},
}

def calculate_inputs(MZ=91.1876,alpha_ew=0.00729735,alpha_s=0.118,Gf=1.1663787*10**(-5)): # calculate a few required EW params from aEWM1, Gf, MZ
    ee2 = 4.*math.pi*alpha_ew # EM coupling squared at MZ
    gs2 = 4.*math.pi*alpha_s # strong coupling squared
    s2w = (1.- math.sqrt(1. - ee2/(math.sqrt(2.)*Gf*MZ**2)))/2. # sin^2(theta_W)
    c2w = (1.-s2w)
    gw2 = ee2/s2w # SU(2) coupling squared
    gp2 = gw2*s2w/c2w # Hypercharge coupling squared
    vev =  2.*MZ*math.sqrt(c2w/gw2)
    # print("ee2:",ee2,"s2w:",s2w,"MZ:",MZ)
    return s2w, c2w, ee2, gw2, gp2, MZ, vev, gs2, alpha_ew,alpha_s


s2w,c2w,ee2,gw2,gp2,MZ,vev,gs2,alpha_ew,alpha_s = calculate_inputs()

COUPLING_DEFAULTS = {
    "MZ": MZ,
    "MW": math.sqrt(MZ**2 *c2w),
    "sin2ThetaW": s2w,
    "alpha": alpha_ew,
    "vev_lam": (vev/1000.),
    "aS": alpha_s,
}

sw = math.sqrt(s2w)
cw = math.sqrt(1 - s2w)
vev_lam = COUPLING_DEFAULTS["vev_lam"]
e = math.sqrt(ee2)
gw = math.sqrt(gw2)
gp = math.sqrt(gp2)

# print(e,s2w,c2w,alpha_ew,MZ,COUPLING_DEFAULTS["MW"])

# vev = 2*COUPLING_DEFAULTS["MZ"]/(math.sqrt(gw2+gp2))
# print(vev,(vev/1000.)**2)

# COUPLING_DEFAULTS["MW"] = math.sqrt(COUPLING_DEFAULTS["MZ"]**2 *c2w)
# print(COUPLING_DEFAULTS["MW"])
# vev = 2*COUPLING_DEFAULTS["MW"]/(gw)

# print(vev,(vev/1000)**2)
def Rosetta_EFT_Higgs_to_Higgs(couplings,delta_m=0):
    couplings['dCw']  = (couplings['dCz'][0]  + delta_m*4.,0)
    couplings['Cww']  = (couplings['Czz'][0]  + couplings['Cza'][0]*2.*s2w  + couplings['Caa'][0] *s2w**2,0)
    couplings['tCww'] = (couplings['tCzz'][0] + couplings['tCza'][0]*2.*s2w + couplings['tCaa'][0]*s2w**2,0)
    couplings['Cwbx'] = ((couplings['Czbx'][0]*gw2 + couplings['Czz'][0]*gp2 - couplings['Caa'][0]*ee2*s2w
                - couplings['Cza'][0]*(gw2-gp2)*s2w )/(gw2-gp2),0)
    couplings['Cabx'] = ((couplings['Czbx'][0]*2.*gw2 + couplings['Czz'][0]*(gw2+gp2) 
                - couplings['Caa'][0]*ee2 - couplings['Cza'][0]*(gw2-gp2))/(gw2-gp2),0)

    return couplings

def Rosetta_EFT_Higgs_to_Warsaw(couplings,delta_m=0):
    warsaw_couplings = {}

    warsaw_couplings['cHbx'] = (( couplings['dCz'][0] + 2.*delta_m
                    + ( couplings['Czbx'][0]*(3.*gw2-gp2) + 2.*couplings['Czz'][0]*gp2 
                      - 2.*couplings['Cza'][0]*gp2*(c2w-s2w) - 2.*couplings['Caa'][0]*gw2*s2w**2
                      )*gw2/(gw2-gp2)/2.
                    )/ vev_lam,0)
        
    warsaw_couplings['cHD'] = (( - ( couplings['Czbx'][0] + couplings['Czz'][0] - couplings['Cza'][0]*(c2w-s2w) 
                    - couplings['Caa'][0]*s2w*c2w
                    )*2.*gw2*gp2/(gw2-gp2) - 4.*delta_m
                )/ vev_lam,0)
                
    warsaw_couplings['cHG'] = (couplings['Cgg'][0]*gs2/4. / vev_lam ,0)
    
    warsaw_couplings['cHW'] = ((couplings['Czz'][0] + couplings['Cza'][0]*2.*s2w + couplings['Caa'][0]*s2w**2)*gw2/4. / vev_lam,0)
    
    warsaw_couplings['cHB'] = ((couplings['Czz'][0] - couplings['Cza'][0]*2.*c2w + couplings['Caa'][0]*c2w**2)*gp2/4. / vev_lam ,0)

    warsaw_couplings['cHWB'] = ((couplings['Czz'][0] - couplings['Cza'][0]*(c2w-s2w) - couplings['Caa'][0]*c2w*s2w)*gw*gp/2. / vev_lam ,0)
    
    warsaw_couplings['tcHG'] = (couplings['tCgg'][0]*gs2/4. / vev_lam,0)
    
    warsaw_couplings['tcHW'] = ((couplings['tCzz'][0] + couplings['tCza'][0]*2.*s2w + couplings['tCaa'][0]*s2w**2)*gw2/4. / vev_lam,0)
    
    warsaw_couplings['tcHB'] = ((couplings['tCzz'][0] - couplings['tCza'][0]*2.*c2w + couplings['tCaa'][0]*c2w**2)*gp2/4. / vev_lam ,0)

    warsaw_couplings['tcHWB'] = ((couplings['tCzz'][0] - couplings['tCza'][0]*(c2w-s2w) - couplings['tCaa'][0]*c2w*s2w)*gw*gp/2. / vev_lam,0) 

    return warsaw_couplings

def Rosetta_Warsaw_to_EFT_Higgs(couplings,delta_v=0):
    higgs_couplings = {}

    delta_m = ( -couplings['cHWB'][0]*gw*gp - couplings['cHD'][0]*gw2/4.
                  -delta_v*gp2
                  )/(gw2-gp2) *vev_lam

    higgs_couplings['dCz'] = ((couplings['cHbx'][0] - couplings['cHD'][0]/4. - 3. *delta_v) *vev_lam,0)

    higgs_couplings['Czbx'] = ((2.*delta_v + couplings['cHD'][0]/2.)/gw2 *vev_lam ,0)
        
    higgs_couplings['Caa']  = (4.*(couplings['cHW'][0]/gw2 + couplings['cHB'][0]/gp2 - couplings['cHWB'][0]/gw/gp) *vev_lam ,0)
        
    higgs_couplings['Czz']  = (4.*( gw2*couplings['cHW'][0] + gp2*couplings['cHB'] [0]
                       + gw*gp*couplings['cHWB'][0] )/(gw2+gp2)**2 *vev_lam ,0)
                     
    higgs_couplings['Cza']  = ((4.*couplings['cHW'][0] - 4.*couplings['cHB'] [0]
                    - 2.*(gw2-gp2)/(gw*gp)*couplings['cHWB'][0])/(gw2+gp2) *vev_lam ,0)
	
    higgs_couplings['Cgg']  = ((4./gs2)*couplings['cHG'][0] *vev_lam,0)
        
    higgs_couplings['tCgg']  = ((4./gs2)*couplings['tcHG'][0] *vev_lam,0)
        
    higgs_couplings['tCaa']  = (4.*(couplings['tcHW'][0]/gw2 + couplings['tcHB'][0]/gp2 - couplings['tcHWB'][0]/gw/gp) *vev_lam,0)
        
    higgs_couplings['tCzz']  = (4.*( gw2*couplings['tcHW'][0] + gp2*couplings['tcHB'] [0]
                       + gw*gp*couplings['tcHWB'][0] )/(gw2+gp2)**2 *vev_lam,0)
                     
    higgs_couplings['tCza']  = ((4.*couplings['tcHW'][0] - 4.*couplings['tcHB'][0]
                    - 2.*(gw2-gp2)/(gw*gp)*couplings['tcHWB'][0])/(gw2+gp2) *vev_lam,0)               

    return higgs_couplings, delta_m

def Rosetta_Warsaw_to_Higgs(couplings,delta_v=0):
    higgs_couplings = {}

    # delta_m = ( -couplings['cHWB'][0]*gw*gp - couplings['cHD'][0]*gw2/4.
    #               -delta_v*gp2/4.
    #               )/(gw2-gp2) * vev_lam

    delta_m = ( -couplings['cHWB'][0]*gw*gp - couplings['cHD'][0]*gw2/4.
                  -delta_v*gp2
                  )/(gw2-gp2) * vev_lam 

    higgs_couplings['dCz'] = ((couplings['cHbx'][0] - couplings['cHD'][0]/4. - 3. *delta_v) *vev_lam,0)

    higgs_couplings['Czbx'] = ((2 *delta_v + couplings['cHD'][0]/2.)/gw2 *vev_lam ,0)
        
    higgs_couplings['Caa']  = (4.*(couplings['cHW'][0]/gw2 + couplings['cHB'][0]/gp2 - couplings['cHWB'][0]/gw/gp) *vev_lam ,0)
        
    higgs_couplings['Czz']  = (4.*( gw2*couplings['cHW'][0] + gp2*couplings['cHB'] [0]
                       + gw*gp*couplings['cHWB'][0] )/(gw2+gp2)**2 *vev_lam ,0)
                     
    higgs_couplings['Cza']  = ((4.*couplings['cHW'][0] - 4.*couplings['cHB'] [0]
                    - 2.*(gw2-gp2)/(gw*gp)*couplings['cHWB'][0])/(gw2+gp2) *vev_lam ,0)
	
    higgs_couplings['Cgg']  = ((4./gs2)*couplings['cHG'][0] *vev_lam,0)
        
    higgs_couplings['tCgg']  = ((4./gs2)*couplings['tcHG'][0] *vev_lam,0)
        
    higgs_couplings['tCaa']  = (4.*(couplings['tcHW'][0]/gw2 + couplings['tcHB'][0]/gp2 - couplings['tcHWB'][0]/gw/gp) *vev_lam,0)
        
    higgs_couplings['tCzz']  = (4.*( gw2*couplings['tcHW'][0] + gp2*couplings['tcHB'] [0]
                       + gw*gp*couplings['tcHWB'][0] )/(gw2+gp2)**2 *vev_lam,0)
                     
    higgs_couplings['tCza']  = ((4.*couplings['tcHW'][0] - 4.*couplings['tcHB'][0]
                    - 2.*(gw2-gp2)/(gw*gp)*couplings['tcHWB'][0])/(gw2+gp2) *vev_lam,0)   

    higgs_couplings = Rosetta_EFT_Higgs_to_Higgs(higgs_couplings,delta_m=delta_m)            

    return higgs_couplings, delta_m

# These are coded exactly the way that Rosetta requires
def calculate_deltaV(couplings,dm,custodial=False):

    isWarsaw = "cHWB" in couplings
    isHiggs = "Czz" in couplings
    isJHU = "ghz1" in couplings 

    if isWarsaw:
        if custodial:
            return (-(1./4.)*cw*(4. * couplings["cHWB"][0] * 1./sw + couplings["cHD"][0] * cw/sw**2))
        else:
            return ((-couplings["cHD"][0]*cw**2 - 4.*cw**2 *dm - 4.*couplings["cHWB"][0]*cw*sw + 4.*dm*sw**2)/(4.*sw**2)) * vev_lam
    elif isHiggs:
        if custodial:
            return 0
        else: 
            return dm/vev_lam + gw2/(2.*(gw2-gp2))*(gw2*couplings['Czbx'][0] + gp2*couplings['Czz'][0] - gp2*(c2w - s2w)*couplings['Cza'][0] - gw2*s2w**2*couplings['Caa'][0]) / vev_lam
    elif isJHU:
        if custodial:
            return
        else:
            return dm + gw2/(2.*(gw2-gp2))*(gw2*couplings['ghz1_prime2'][0]*((s2w)/ee2 *MZ**2/10000.**2) + gp2*couplings['ghz2'][0]*(-(2*s2w*c2w)/ee2) - gp2*(c2w - s2w)*couplings['ghzgs2'][0]*(-(2*sw*cw)/ee2) - gw2*s2w**2*couplings['ghgsgs2'][0]*(-2.0/ee2)) / vev_lam 

def calculate_deltaM(couplings,dv,custodial=False):
    
    isWarsaw = "cHWB" in couplings
    isHiggs = "Czz" in couplings
    isJHU = "ghz1" in couplings 

    if custodial:
        return 0
    else:
        return (-((couplings["cHD"][0]*cw**2)/(4.*(cw**2 - sw**2))) - (couplings["cHWB"][0]*cw*sw)/(cw**2 - sw**2) - (dv*sw**2)/(cw**2 - sw**2)) * vev_lam

def run_rosetta(input_basis, output_basis, couplings,custodial=False,dm=None,dv=None):

    if custodial:
        if input_basis == "eft_hbasis":
            delta_m = calculate_deltaM(couplings,dv,custodial=True)
        elif input_basis == "warsaw":
            delta_v = calculate_deltaV(couplings,dm,custodial=True)
            delta_m = calculate_deltaM(couplings,delta_v,custodial=True)
    else:
        delta_v = dv
        delta_m = dm

    if input_basis == "eft_hbasis" and output_basis == "hbasis":
        return Rosetta_EFT_Higgs_to_Higgs(couplings,delta_m=delta_m)
    elif input_basis == "eft_hbasis" and output_basis == "warsaw":
        return Rosetta_EFT_Higgs_to_Warsaw(couplings,delta_m=delta_m)
    elif input_basis == "warsaw" and output_basis == "eft_hbasis":
        return Rosetta_Warsaw_to_EFT_Higgs(couplings,delta_v=delta_v)
    elif input_basis == "warsaw" and output_basis == "hbasis":
        return Rosetta_Warsaw_to_Higgs(couplings,delta_v=delta_v)
    

def run_lexicon(input_basis, output_basis, couplings,custodial=False,dm=None,dv=None,triple_quartic_gauge=False):
    """
    Call JHUGenLexicon to translate couplings from input_basis to output_basis.
    couplings is a dict {name: (Re, Im)}.
    Returns a dict {name: (Re, Im)} of the parsed output.
    """
    args = ["./JHUGenLexicon",
            f"input_basis={input_basis}",
            f"output_basis={output_basis}"]
    for name, (re_part, im_part) in couplings.items():
        args.append(f"{name}={re_part},{im_part}")
    for name,val in COUPLING_DEFAULTS.items():
        args.append(f"{name}={val}")
    if dm:
        args.append(f"delta_m={dm}")
    if dv:
        args.append(f"delta_v={dv}")
    if custodial:
        args.append(f"custodial_symmetry={custodial}")
    if triple_quartic_gauge:
        args.append(f"include_triple_quartic_gauge={triple_quartic_gauge}")

    result = subprocess.run(args, capture_output=True, text=True, check=True)
    # Parse output of the form "<coupling>=<Re>,<Im> <coupling>=<Re>,<Im> ..."
    parsed = {}
    for token in result.stdout.split():
        name, values = token.split("=")
        re_part, im_part = values.split(",")
        parsed[name] = (float(re_part), float(im_part))
    # print(parsed)

    return parsed
    

def test_convergence(start_basis, target_family,custodial=False):
    """
    Check the convergence of start_basis to the EFT and amplitude-level
    variants of the target family. For each trial, round-trip translate
    through each variant and print the per-coupling differences.
    """
    variants = BASIS_VARIANTS[target_family]

    compare_basis_1 = variants["eft"]
    compare_basis_2 = variants["amp"]

    initial = generate_random_couplings(start_basis)
    translation_eft = run_lexicon(start_basis, compare_basis_1, initial,custodial=custodial)
    translation_amp = run_lexicon(start_basis, compare_basis_2, initial,custodial=custodial)

    print(f"--- Trial: {start_basis} -> {compare_basis_1} / {compare_basis_2} ---")
    print("Differences (final - initial):")
    failed_test = False
    for name, (re_init, im_init) in translation_eft.items():
        re_final, im_final = translation_amp.get(name, (0.0, 0.0))
        if abs(re_final - re_init) > 1e-4 or abs(im_final - im_init) > 1e-4 :
            print(re_init,re_final)
            failed_test = True
            print(f"  {name}: dRe={re_final - re_init:.6e}, dIm={im_final - im_init:.6e}")

    if failed_test:
        print("------ WARNING: Not Self Consistent ----------")
    else:
        print("------ Test Succesful! Translation Consistent ----------")
    print()

def compare_to_rosetta(start_basis,output_basis,dm=0,dv=0,custodial=False):

    initial = generate_random_couplings(start_basis)
    if start_basis == "eft_hbasis" and output_basis == "hbasis":
        
        translation_lexicon = run_lexicon(start_basis,output_basis,initial,dm=dm,custodial=custodial)
        translation_rosetta = run_rosetta(start_basis,output_basis,initial,dm=dm,custodial=custodial)

    if start_basis == "eft_hbasis" and output_basis == "warsaw":

        translation_lexicon = run_lexicon(start_basis,output_basis,initial,dm=dm,custodial=custodial)
        translation_rosetta = run_rosetta(start_basis,output_basis,initial,dm=dm,custodial=custodial)

    if start_basis == "warsaw" and output_basis == "eft_hbasis":

        translation_lexicon = run_lexicon(start_basis,output_basis,initial,dv=dv,custodial=custodial)
        translation_rosetta,_ = run_rosetta(start_basis,output_basis,initial,dv=dv,custodial=custodial)

    if start_basis == "warsaw" and output_basis == "hbasis":

        translation_lexicon = run_lexicon(start_basis,output_basis,initial,dv=dv,custodial=custodial)
        translation_rosetta,_ = run_rosetta(start_basis,output_basis,initial,dv=dv,custodial=custodial)

    print(f"--- Testing {start_basis} -> {output_basis} Lexicon vs Rosetta ---")
    print("--- Differences (final - initial): ---")
    failed_test = False
    for name, (re_init, im_init) in translation_lexicon.items():
        re_final, im_final = translation_rosetta.get(name, (0.0, 0.0))
        if abs(re_final - re_init) > 1e-4 or abs(im_final - im_init) > 1e-4 :
            print(f"  {name}: dRe={(re_final - re_init) / re_init * 100:.6f}%, dIm={(im_final - im_init) * 100:.6f}%")
            failed_test = True
    if failed_test:
            print("------ WARNING: Not Self Consistent ----------")
    else:
        print("------ Test Succesful! Translation Consistent ----------")
    print()


def compare_triple_quartic_relations(start_basis,output_basis,dm=0,dv=0,custodial=False):

    initial = generate_random_couplings(start_basis)
    
    translation_lexicon = run_lexicon(start_basis,output_basis,initial,dm=dm,dv=dv,custodial=custodial)
    translation_lexicon_triple = run_lexicon(start_basis,output_basis,initial,dm=dm,dv=dv,custodial=custodial,triple_quartic_gauge=True)


    print(f"--- Testing {start_basis} -> {output_basis} Lexicon Tripe_Gauge_Couplings (Custodial = {custodial}) ---")
    print("--- Differences (final - initial): ---")
    failed_test = False
    for name, (re_init, im_init) in translation_lexicon.items():
        re_final, im_final = translation_lexicon_triple.get(name, (0.0, 0.0))
        if abs(re_final - re_init) > 1e-4 or abs(im_final - im_init) > 1e-4 :
            print(f"  {name}: dRe={(re_final - re_init) / re_init * 100:.6f}%, dIm={(im_final - im_init) * 100:.6f}%")
            failed_test = True
    if failed_test:
            print("------ WARNING: Not Self Consistent ----------")
    else:
        print("------ Test Succesful! Translation Consistent ----------")
    print()

def generate_random_couplings(basis):
    """Assign random complex values to every coupling in the given basis."""
    return {
        name: (1, 0)
        for name in VALID_COUPLINGS[basis]
    }
    # coupling_dict =  {
    #     name: (0, 0)
    #     for name in VALID_COUPLINGS[basis]
    # }
    # coupling_dict["ghgsgs2"] = (1,0)
    # coupling_dict["ghz1_prime2"] = (1.,0)
    return coupling_dict


def compare_alternative_paths(path1, path2, custodial=False, dm=0, dv=0):
    """
    Compare chained translations along two alternative paths with the same
    starting basis. For example:
        path1 = ["eft_jhu", "eft_hbasis", "warsaw"]   (indirect)
        path2 = ["eft_jhu", "warsaw"]                 (direct)
    Both paths must start from the same basis and should end in the same
    basis so the final couplings can be compared one-to-one.
    """
    if path1[0] != path2[0]:
        raise ValueError(
            f"Paths must start from the same basis, got {path1[0]} and {path2[0]}"
        )
    if path1[-1] != path2[-1]:
        raise ValueError(
            f"Paths must end in the same basis for comparison, got {path1[-1]} and {path2[-1]}"
        )

    start_basis = path1[0]
    initial = generate_random_couplings(start_basis)
    def translate_along_path(path, couplings):
        """Chain run_lexicon over consecutive basis pairs in the path."""
        current = couplings
        # print(path)
        # print(initial)
        for i in range(len(path) - 1):
            current = run_lexicon(
                path[i], path[i + 1], current,
                custodial=custodial, dm=dm, dv=dv
            )
            # print(current)
        return current

    translation_path1 = translate_along_path(path1, initial)
    translation_path2 = translate_along_path(path2, initial)

    print(f"--- Comparing paths: {' -> '.join(path1)} vs {' -> '.join(path2)} (Custodial = {custodial}) ---")
    print("--- Differences (path1 - path2): ---")
    failed_test = False
    for name, (re_init, im_init) in initial.items():
        re_p1, im_p1 = translation_path1.get(name, (0.0, 0.0))
        re_p2, im_p2 = translation_path2.get(name, (0.0, 0.0))
        # Guard against division by zero when printing relative differences
        denom = re_init if re_init != 0 else 1.0
        if abs(re_p1 - re_p2) > 1e-4 or abs(im_p1 - im_p2) > 1e-4:
            print(f"  {name}: dRe={(re_p1 - re_p2) / denom * 100:.6f}%, "
                  f"dIm={(im_p1 - im_p2) * 100:.6f}%")
            failed_test = True
    if failed_test:
        print("------ WARNING: Paths Not Consistent ----------")
    else:
        print("------ Test Succesful! Alternative Paths Consistent ----------")
    print()


def test_round_trip(start_basis, compare_basis="warsaw",custodial=False,dv_test=0,dm_test=0,test_rosetta=False):
    """Test start_basis -> compare_basis -> start_basis and print the differences."""
    initial = generate_random_couplings(start_basis)

    # Translate to compare_basis and back

    # Try to calculate the shifts in the correct way #
    if start_basis == "warsaw" and (compare_basis == "eft_hbasis" or compare_basis == "eft_jhu"):
        dm = calculate_deltaM(initial,dv_test,custodial=custodial)
        if test_rosetta:
            translated,dm_ros = run_rosetta(start_basis, compare_basis, initial,custodial=custodial,dv=dv_test)
            final = run_rosetta(compare_basis, start_basis, translated,custodial=custodial,dm=dm_ros)
        else:
            translated = run_lexicon(start_basis, compare_basis, initial,custodial=custodial,dv=dv_test)
            final = run_lexicon(compare_basis, start_basis, translated,custodial=custodial,dm=dm)
    elif start_basis == "eft_hbasis" and compare_basis == "warsaw":
        dv = calculate_deltaV(initial,dm_test,custodial=custodial)
        if test_rosetta:
            translated = run_rosetta(start_basis, compare_basis, initial,custodial=custodial,dm=dm_test)
            final = run_rosetta(compare_basis, start_basis, translated,custodial=custodial,dv=dv)
        else:
            translated = run_lexicon(start_basis, compare_basis, initial,custodial=custodial,dm=dm_test)
            final = run_lexicon(compare_basis, start_basis, translated,custodial=custodial,dv=dv)
        dm = calculate_deltaM(translated,dv,custodial=custodial)

    elif start_basis == "eft_jhu" and compare_basis == "warsaw":
        dv = calculate_deltaV(initial,dm_test,custodial=custodial)
        translated = run_lexicon(start_basis, compare_basis, initial,custodial=custodial,dm=dm_test)
        final = run_lexicon(compare_basis, start_basis, translated,custodial=custodial,dv=dv)
    else:
        translated = run_lexicon(start_basis, compare_basis, initial,custodial=custodial)
        final = run_lexicon(compare_basis, start_basis, translated,custodial=custodial)

    # print(translated)
    
    # print(final)

    print(f"--- Trial : {start_basis} -> {compare_basis} -> {start_basis} and Custodial = {custodial} ---")
    #print("Initial input:")
    #for name, (re_part, im_part) in initial.items():
    #    print(f"  {name}={re_part},{im_part}")
    print("--- Differences (final - initial): ---")
    failed_test = False
    for name, (re_init, im_init) in initial.items():
        re_final, im_final = final.get(name, (0.0, 0.0))
        if abs(re_final - re_init) > 1e-4 or abs(im_final - im_init) > 1e-4 :
            print(name,re_init,re_final)
            # print(translated,final)
            failed_test = True
            print(f"  {name}: dRe={re_final - re_init:.6e}, dIm={im_final - im_init:.6e}")
        
    if failed_test:
        print("------ WARNING: Not Self Consistent ----------")
    else:
        print("------ Test Succesful! Translation Consistent ----------")
    print()


if __name__ == "__main__":


    print("---------------------------------------------------------------")
    print("------------- Round Trips with JHUGenLexicon ------------------")
    print("---------------------------------------------------------------")
    print()

    for custodial in [True,False]:
        test_round_trip("eft_jhu",custodial=custodial)
        test_round_trip("eft_jhu", compare_basis="eft_hbasis",custodial=custodial)

        test_round_trip("warsaw", compare_basis="eft_jhu",custodial=custodial)
        test_round_trip("warsaw", compare_basis="eft_hbasis",custodial=custodial,dv_test=5)

        test_round_trip("eft_hbasis",custodial=custodial,dm_test=3)
        test_round_trip("eft_hbasis",custodial=custodial)

    print("---------------------------------------------------------------")
    print("------------- Check consistent TQG with JHUGenLexicon ---------")
    print("---------------------------------------------------------------")
    print()

    for custodial in [True,False]:
         compare_triple_quartic_relations("eft_jhu","amp_jhu",custodial=custodial)
         compare_triple_quartic_relations("eft_jhu","hbasis",custodial=custodial)
         compare_triple_quartic_relations("eft_hbasis","amp_jhu",custodial=custodial)
         compare_triple_quartic_relations("eft_hbasis","hbasis",custodial=custodial)
         compare_triple_quartic_relations("warsaw","hbasis",custodial=custodial)
         compare_triple_quartic_relations("warsaw","amp_jhu",custodial=custodial)
         compare_triple_quartic_relations("warsaw","eft_hbasis",custodial=custodial)
         compare_triple_quartic_relations("warsaw","eft_jhu",custodial=custodial)

    print("---------------------------------------------------------------")
    print("---------- Comparisons with ROSETTA SOURCE CODE ---------------")
    print("---------------------------------------------------------------")
    print()
    compare_to_rosetta("eft_hbasis","hbasis",dm=1)
    compare_to_rosetta("eft_hbasis","warsaw",dm=1)
    compare_to_rosetta("warsaw","eft_hbasis",dv=1)
    compare_to_rosetta("warsaw","hbasis",dv=1)

    print("---------------------------------------------------------------")
    print("------- Comparisons with ROSETTA SOURCE CODE (Custodial) ------")
    print("---------------------------------------------------------------")
    print()
    compare_to_rosetta("eft_hbasis","hbasis",custodial=True)
    compare_to_rosetta("eft_hbasis","warsaw",custodial=True)
    compare_to_rosetta("warsaw","eft_hbasis",custodial=True)
    compare_to_rosetta("warsaw","hbasis",custodial=True)

    #test_round_trip("eft_hbasis",custodial=False,test_rosetta=True)
    #test_round_trip("eft_hbasis",custodial=True,test_rosetta=True)
    #test_round_trip("warsaw", compare_basis="eft_hbasis",custodial=False,test_rosetta=True)
    #test_round_trip("warsaw", compare_basis="eft_hbasis",custodial=True,test_rosetta=True)

    print("---------------------------------------------------------------")
    print("------- Test if the eft and non eft translations agree --------")
    print("---------------------------------------------------------------")
    print()
    
    for custodial in ["True","False"]:
         print("---------------------------------------------------------------")
         print(f"---------------- Custodial Symmetry = {custodial} ------------")
         print("---------------------------------------------------------------")
         print()
         test_convergence("warsaw","hbasis",custodial=custodial)
         test_convergence("warsaw","jhu",custodial=custodial)
         test_convergence("eft_jhu","hbasis",custodial=custodial)
         test_convergence("eft_hbasis","jhu",custodial=custodial)
    

    print("---------------------------------------------------------------")
    print("----------------- Test Alternative Pathways -------------------")
    print("---------------------------------------------------------------")
    print()

    compare_alternative_paths(["warsaw", "eft_hbasis", "warsaw"],["warsaw", "eft_jhu","warsaw"],custodial=True)
    compare_alternative_paths(["eft_jhu", "eft_hbasis", "warsaw"],["eft_jhu", "warsaw"],custodial=True)
    compare_alternative_paths(["warsaw","eft_jhu","eft_hbasis","warsaw","eft_hbasis","eft_jhu"],["warsaw", "eft_jhu"],custodial=True)
    compare_alternative_paths(["warsaw", "eft_jhu", "eft_hbasis"],["warsaw", "eft_hbasis"],custodial=True)
    compare_alternative_paths(["eft_jhu", "eft_hbasis","amp_jhu"],["eft_jhu","warsaw", "amp_jhu"],custodial=True)
    compare_alternative_paths(["eft_jhu", "eft_hbasis","warsaw","eft_jhu"],["eft_jhu","warsaw","eft_jhu"],custodial=True)
    compare_alternative_paths(["eft_jhu", "warsaw","eft_hbasis","eft_jhu"],["eft_jhu","warsaw","eft_jhu"],custodial=True)
    compare_alternative_paths(["eft_hbasis","eft_jhu","warsaw"],["eft_hbasis","warsaw"],custodial=True)
    compare_alternative_paths(["eft_jhu","eft_hbasis", "warsaw", "eft_hbasis"],["eft_jhu","warsaw", "eft_jhu","eft_hbasis"],custodial=True)

