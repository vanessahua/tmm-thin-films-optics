# TMM calculator and graph visualiser for multilayer optics analysis. See README for details.
# Created: 23/02/2026
# Last Updated: 10/11/2026

import numpy as np
import matplotlib.pyplot as plt

def arcsin(x):
    """
    (float) -> float or numpy.complex
    Handles complex angles when the content of arcsin is not between -1 and 1.
    
    """
    if abs(x) <= 1:
        return np.arcsin(x)
    else:
        cos_theta2 = -1j * np.sqrt(x ** 2 - 1)
        return np.arccos(cos_theta2)


def fresnel(n1, n2, theta1):
    """
    (float, float, float) -> dict[str: numpy.complex or float,]
    Returns the amplitude coefficients in both s and p polarization at an interface
    according to Fresnel's equations in the form of a dictionnary with keys: 'r_s', 'r_p',
    't_s', 't_p'.
    
    """
    # Angle of refraction
    theta2 = arcsin((n1 * np.sin(theta1)) / n2)

    # Fresnel equations
    r_s = (n1 * np.cos(theta1) - n2 * np.cos(theta2)) / (n1 * np.cos(theta1) + n2 * np.cos(theta2)) 
    r_p = (n1 * np.cos(theta2) - n2 * np.cos(theta1)) / (n1 * np.cos(theta2) + n2 * np.cos(theta1))
    t_s = (2 * n1 * np.cos(theta1)) / (n1 * np.cos(theta1) + n2 * np.cos(theta2))
    t_p = (2 * n1 * np.cos(theta1)) / (n1 * np.cos(theta2) + n2 * np.cos(theta1))

    return {'r_s':r_s, 'r_p':r_p, 't_s':t_s, 't_p':t_p}


def propagation_matrix(n1, n2, d, lambda0, theta1):
    """
    (float, float, float, float, float) -> ndarray[list[numpy.complex, int],]
    Returns the phase-propagation matrix for a layer with light of wavelength in 
    vacuum lambda0 that has propagated through a medium of refractive index n2 
    and of thickness d in the form of a 2D matrix.
    
    """
    theta2 = arcsin((n1 * np.sin(theta1)) / n2)
    delta = (2 * np.pi * d * n2 * np.cos(theta2)) / lambda0
    return np.array([[np.exp(-1j * delta), 0],[0, np.exp(1j * delta)]])


def s_transfer_matrix(ref_s,tra_s):
    """
    (float, float) -> ndarray[list[float,],]
    Returns the 2 x 2 transfer matrix of s-polarized light at an interface.
    """
    return np.array([[1 / tra_s, ref_s / tra_s], [ref_s / tra_s, 1 / tra_s]])


def p_transfer_matrix(ref_p, tra_p):
    """
    (float, float) -> ndarray[list[float,],]
    Returns the 2 x 2 transfer matrix of p-polarized light at an interface.

    """
    return np.array([[1 / tra_p, ref_p / tra_p], [ref_p / tra_p, 1 / tra_p]])


def RT_unpolarized(n, d, theta, lambda0):
    """
    (float, float, float, float) -> dict[str: numpy.complex or float,]
    Returns the final reflectance and transmittance of unpolarized, s-polarized, 
    and p-polarized light in a defined optical system in the form of a dictionary'
    with keys 'R_s', 'R_p', 'T_s', 'T_p', 'R', 'T'.

    """
    num_interface = len(n) - 1
    Matrix_s = np.identity(2)
    Matrix_p = np.identity(2)
    for i in range(num_interface):
        fresnel_coefficient = fresnel(n[i], n[i+1], theta[i])
        interface_s = s_transfer_matrix(fresnel_coefficient['r_s'], fresnel_coefficient['t_s'])
        interface_p = p_transfer_matrix(fresnel_coefficient['r_p'], fresnel_coefficient['t_p'])
        Matrix_s = Matrix_s @ interface_s
        Matrix_p = Matrix_p @ interface_p

        if i < num_interface - 1:
            propagation = propagation_matrix(n[i], n[i+1], d[i], lambda0, theta[i])
            Matrix_s = Matrix_s @ propagation
            Matrix_p = Matrix_p @ propagation

    coeff_reflection_s = Matrix_s[1, 0] / Matrix_s[0, 0]
    coeff_transmission_s = 1 / Matrix_s[0, 0]
    
    coeff_reflection_p = Matrix_p[1, 0] / Matrix_p[0, 0]
    coeff_transmission_p = 1 / Matrix_p[0, 0]
    
    R_s = np.abs(coeff_reflection_s) ** 2
    R_p = np.abs(coeff_reflection_p) ** 2
    
    T_s = np.abs(coeff_transmission_s) ** 2 * (n[-1] * np.cos(theta[-1])) / (n[0] * np.cos(theta[0]))
    T_p = np.abs(coeff_transmission_p) ** 2 * (n[-1] * np.cos(theta[-1])) / (n[0] * np.cos(theta[0]))

    R = (R_s + R_p) / 2
    T = np.real((T_s + T_p) / 2)

    T_s = np.real(T_s)
    T_p = np.real(T_p)

    return {'R_s':R_s, 'R_p':R_p, 'T_s':T_s, 'T_p':T_p, 'R': R, 'T': T}


def ask_or_skip(prompt, skip, placeholder):
    """
    (str, bool, float) -> float
    Asks for a number, unless it is the parameter being varied in the graph (then 
    returns the placeholder).

    """
    if skip:
        return placeholder
    
    while True:
        try:
            value = float(input(prompt))
            break
        except ValueError:
            print("Invalid input. Enter a number. ")
    return value


def build_system(vary =  None):
    """
    (int or None) -> (float, int, list, list, list, int or None)
    Asks the user to define the optical system. If 'vary' is the number of a graph parameter, 
    that parameter is not asked for since the graph sweeps over it (unless it is the number of 
    interfaces). Otherwise, asks to input the wavelength, the number of interfaces, and the 
    refractive index and the thickness of each medium. Returns the index of the medium to 
    vary for thickness or refractive index.
    vary: 1 = wavelength, 2 = angle, 3 = thickness, 4 = refractive index, 5 = number of interfaces, None = calculate

    """
    lambda0 = ask_or_skip("Wavelength (nm): ", vary == 1, 500) * (10 ** (-9))

    while True:
        try:
            num_interface = int(input("Number of interfaces: "))
            if num_interface >= 1:
                break
            print("Number of interfaces must be at least 1.")
        except ValueError:
            print("Invalid input. Enter a whole number.")

    vary_index = None
    if vary == 3:
        if num_interface < 2:
            print("Cannot vary thickness: need at least 2 interfaces. No internal layer exists!")
            return None

        while True:
            try:
                vary_index = int(input(f"Choice of the medium where the thickness will vary (2 to {num_interface}): ")) - 1
                if 1 <= vary_index < num_interface:
                    break
                print(f"Invalid choice. Enter a number between 2 and {num_interface}.")
            except ValueError: 
                print("Invalid input. Enter a whole number.")
            
    elif vary == 4:
        while True:
            try:
                vary_index = int(input(f"Choice of the medium whose refractive index will be varied (1 to {num_interface + 1}): ")) - 1
                if 0 <= vary_index <= num_interface:
                    break
                print(f"Invalid choice. Enter a number between 1 and {num_interface + 1}.")
            except ValueError:
                print("Invalid input. Enter a whole number.")
                
    n = []
    d = []
    theta = []
    for i in range(num_interface + 1):
        skip_n = (vary == 4 and i == vary_index)
        skip_d = (vary == 3 and i == vary_index)
        if i == 0:
            n.append(ask_or_skip("Refractive index of the first medium (n{}): ".format(i + 1), skip_n, 1.0))
            theta.append(np.radians(ask_or_skip("Angle of incidence in degrees (theta{}): ".format(i + 1), vary == 2, 0.0)))
        elif i == num_interface:
            n.append(ask_or_skip("Refractive index of the last medium (n{}): ".format(i + 1), skip_n, 1.0))
            theta_next = arcsin((n[i - 1] / n[i]) * np.sin(theta[i - 1]))
            theta.append(theta_next)
        else:
            n.append(ask_or_skip("Refractive index of the medium {} (n{}): ".format(i + 1, i + 1), skip_n, 1.0))
            d.append(ask_or_skip("Thickness of medium {} in nm (d{}): ".format(i + 1, i + 1), skip_d, 100) * (10 ** (-9)))
            theta_next = arcsin((n[i - 1] / n[i]) * np.sin(theta[i - 1]))
            theta.append(theta_next)

    return lambda0, num_interface, n, d, theta, vary_index


def compute_RT(n, d, theta, lambda0):
    """
    (float, float, float, float) -> (float, float)
    Computes the reflectance and transmittance of unpolarized light using the function RT_unpolarized,
    and returns them as a tuple (R, T).

    """
    res = RT_unpolarized(n, d, theta, lambda0)
    return res['R'], res['T']


def main():
    """
    (None) -> None
    Runs the interactive menu loop of the TMM calculator.

    Presents a main menu allowing the user to:
    1. Calculate the reflectance and transmittance of a defined optical system.
    2. Plot how R and T vary with a chosen parameter (wavelength, angle of
      incidence, thickness of a layer, refractive index of a medium, or
      number of interfaces).
    3. Quit (available after at least one calculation or plot).

    All inputs are read from the user via input() prompts; all results are
    printed to the console, and plot results are displayed with matplotlib.

    Returns when the user selects the quit option.

    """
    rerun = False
    while True:
        print("==========================================================")
        print("MAIN MENU")
        print("  1. Calculate reflectance and transmittance")
        print("  2. Plot a graph")
        if rerun:
            print("  3. Quit")
        while True:
            try:
                mode = int(input("Select the number corresponding to what you would like to do: "))
                valid = [1, 2, 3] if rerun else [1, 2]
                if mode in valid:
                    break
            except ValueError:
                pass
            print("Invalid option! Select 1, 2 or 3.")

        if mode == 3:
            print("Goodbye.")
            return
        
        variable_graph = None
        if mode == 2:
            print("==========================================================")
            print("  CHOICE OF PARAMETERS")
            print("==========================================================")
            print("  1. Wavelength")
            print("  2. Angle of incidence")
            print("  3. Thickness of medium")
            print("  4. Refractive index")
            print("  5. Number of interfaces")
            while True:
                try:
                    variable_graph = int(input("Corresponding number of the parameter to vary: "))
                    if 1 <= variable_graph <= 5:
                        break
                except ValueError:
                    pass
                print("Invalid option! Select a valid option (1-5).")

        print("==========================================================")
        print("DEFINING THE OPTICAL SYSTEM...")
        result = build_system(vary = variable_graph)
        if result is None:
            continue
        lambda0, num_interface, n, d, theta, vary_index = result
        print("==========================================================")

        if mode == 1:
            print("  REFLECTANCE AND TRANSMITTANCES")
            print("==========================================================")

            info_RT = RT_unpolarized(n, d, theta, lambda0)
            reflectance_s = info_RT['R_s']
            reflectance_p = info_RT['R_p']
            unpolarized_r = info_RT['R']
            transmittance_s = info_RT['T_s']
            transmittance_p = info_RT['T_p']
            unpolarized_t = info_RT['T']

            print(f"  Total relative reflected and transmitted intensities for s-polarization: Reflectance = {reflectance_s:.4f} and Transmittance = {transmittance_s:.4f}")
            print(f"  Total relative reflected and transmitted intensities for p-polarization: Reflectance = {reflectance_p:.4f} and Transmittance = {transmittance_p:.4f}")
            print(f"  Total relative reflected and transmitted intensities for unpolarized light: Reflectance = {unpolarized_r:.4f} and Transmittance = {unpolarized_t:.4f}")
            rerun = True
            continue

        if variable_graph == 1: #wavelength
            wavelengths = np.linspace(350 * (10 ** (-9)), 750 * (10 ** (-9)), 1000)
            R_graph = []
            T_graph = []
            for wl in wavelengths:
                R, T = compute_RT(n, d, theta, wl)
                R_graph.append(R)
                T_graph.append(T)

            # Collecting peaks in the graph
            R_array = np.array(R_graph)
            T_array = np.array(T_graph)

            i_Rmax, i_Rmin = np.argmax(R_array), np.argmin(R_array)
            i_Tmax, i_Tmin = np.argmax(T_array), np.argmin(T_array)

            wl_ref_max = wavelengths[i_Rmax] / (10 ** (-9))
            wl_ref_min = wavelengths[i_Rmin] / (10 ** (-9))
            wl_tr_max = wavelengths[i_Tmax] / (10 ** (-9))
            wl_tr_min = wavelengths[i_Tmin] / (10 ** (-9))

            print(f"Extrema of reflectance: {R_array[i_Rmin]:.2f} at {wl_ref_min:.2f} nm (min), {R_array[i_Rmax]:.2f} at {wl_ref_max:.2f} nm (max)")
            print(f"Extrema of transmittance: {T_array[i_Tmin]:.2f} at {wl_tr_min:.2f} nm (min), {T_array[i_Tmax]:.2f} at {wl_tr_max:.2f} nm (max)")
            plt.plot(wavelengths * (10 ** 9), R_graph, "-b", label = "Reflectance")
            plt.plot(wavelengths * (10 ** 9), T_graph, "-r", label = "Transmittance")
            plt.xlabel("Wavelength in vacuum (nm)")
            plt.ylabel("Relative Intensity")
            title_interface = "interface" if num_interface == 1 else "interfaces"
            plt.title(f"Influence of the Wavelength on Reflectance and Transmittance ({num_interface} {title_interface})")
            plt.legend()
            plt.grid()
            plt.show()
            rerun = True
            continue
            
        elif variable_graph == 2: # angle of incidence
            angles_degrees = np.linspace(0, 89.9999, 2000)
            angles_radians = np.radians(angles_degrees)
            R_graph = []
            T_graph = []
            for angle in angles_radians: # index
                theta_update = theta.copy()
                theta_update[0] = angle # incident
                
                for j in range(1, len(theta_update)):
                    theta_update[j] = arcsin((n[j - 1] / n[j]) * np.sin(theta_update[j - 1])) #subsequent angles...
                
                R, T = compute_RT(n, d, theta_update, lambda0)
                R_graph.append(R)
                T_graph.append(T)

            if n[0] > n[-1]:
                ratio = n[-1] / n[0]
                degree_critical_angle = np.degrees(arcsin(ratio))
                print(f"Critical angle: {degree_critical_angle:.2f}°")
            
            plt.plot(angles_degrees, R_graph, "-b", label = "Reflectance")
            plt.plot(angles_degrees, T_graph, "-r", label = "Transmittance")
            plt.xlabel("Angle of Incidence (°)")
            plt.ylabel("Relative Intensity")
            title_interface = "interface" if num_interface == 1 else "interfaces"
            plt.title(f"Influence of the Incident Angle on Reflectance and Transmittance ({num_interface} {title_interface})")
            plt.legend()
            plt.grid()
            plt.show()
            rerun = True
            continue
            
        elif variable_graph == 3: #thickness
            slab_index = vary_index - 1     
            thicknesses = np.linspace(100 * (10 ** (-9)), 1000 * (10 ** (-9)), 900)
            R_graph = []
            T_graph = []
            
            for thickness in thicknesses:
                d_update = d.copy()
                d_update[slab_index] = thickness # variation of thickness of the layer chosen by the user
                R, T = compute_RT(n, d_update, theta, lambda0)
                R_graph.append(R)
                T_graph.append(T)
                
            reflectance_max = max(R_graph)
            reflectance_min = min(R_graph)
            transmittance_min = min(T_graph)
            transmittance_max = max(T_graph)
            print(f"Extrema of reflectance: {reflectance_min:.2f} (min), {reflectance_max:.2f} (max)")
            print(f"Extrema of transmittance: {transmittance_min:.2f} (min), {transmittance_max:.2f} (max)")

            R = np.array(R_graph)
            peaks = np.where((R[1:-1] > R[:-2]) & (R[1:-1] > R[2:]))[0] + 1
            if len(peaks) >= 2:
                period = np.mean(np.diff(thicknesses[peaks])) * (10 ** 9)
                print(f"Average distance between peaks in oscillations: {period:.2f} nm")

            plt.plot(thicknesses * (10 ** 9), R_graph, "-b", label = "Reflectance")
            plt.plot(thicknesses * (10 ** 9), T_graph, "-r", label = "Transmittance")
            plt.xlabel(f"Thickness of Medium {slab_index + 2} (nm)")
            plt.ylabel("Relative Intensity")
            title_interface = "interface" if num_interface == 1 else "interfaces"
            plt.title(f"Influence of the Thickness of the Medium {slab_index+2} on Reflectance and Transmittance ({num_interface} {title_interface})")
            plt.legend()
            plt.grid()
            plt.show()
            rerun = True
            continue
            
        elif variable_graph == 4: # refractive index
            medium_choice = vary_index

            ref_index = np.linspace(1.0, 4.0, 500)
            R_graph = []
            T_graph = []
                
            for indice in ref_index:
                n_update = n.copy()
                n_update[medium_choice] = indice
                theta_update=theta.copy()
                
                for i in range(1, len(theta_update)):
                    theta_update[i] = arcsin((n_update[i - 1] / n_update[i]) * np.sin(theta_update[i - 1]))
                        
                R, T = compute_RT(n_update, d, theta_update, lambda0)
                R_graph.append(R)
                T_graph.append(T)
            
            plt.plot(ref_index, R_graph, "-b", label="Reflectance")
            plt.plot(ref_index, T_graph, "-r", label="Transmittance")
            plt.xlabel("Refractive Index")
            plt.ylabel("Relative Intensity")
            title_interface = "interface" if num_interface == 1 else "interfaces"
            plt.title(f"Influence of the Refractive Index of Medium {medium_choice+1} on Reflectance and Transmittance ({num_interface} {title_interface})")
            plt.legend()
            plt.grid()
            plt.show()
            rerun = True
            continue

        elif variable_graph == 5: #number of interfaces
            max_interfaces = num_interface
            interfaces = range(1, max_interfaces + 1)
            R_graph = []
            T_graph = []
            for num_int in interfaces:
                if num_int == 1:
                    n_subset = [n[0], n[-1]]
                else:
                    n_subset =[n[0]] + n[1:num_int] + [n[-1]]
                d_subset = d[:num_int - 1] if num_int > 1 else []
                theta_subset = theta[:num_int+1].copy()
                for j in range(1, len(theta_subset)):
                    theta_subset[j] = arcsin((n_subset[j - 1] / n_subset[j]) * np.sin(theta_subset[j - 1]))
                R, T = compute_RT(n_subset, d_subset, theta_subset, lambda0)
                R_graph.append(R)
                T_graph.append(T)
                
            plt.plot(interfaces, R_graph, "ob", label = "Reflectance")
            plt.plot(interfaces, T_graph, "or", label = "Transmittance")
            plt.xlabel("Number of Interfaces")
            plt.ylabel("Relative Intensity")
            plt.title("Influence of the Number of Interfaces on Reflectance and Transmittance")
            plt.legend()
            plt.grid()
            plt.show()
            rerun = True
            continue


if __name__ == "__main__":
    main()