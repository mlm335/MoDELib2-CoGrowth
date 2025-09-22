import numpy as np

def compute_factor(desired_ratio, T, Emc):
    kb = 8.617333262e-5  # Boltzmann constant in eV/K
    return Emc + kb * T * np.log(desired_ratio**6)

def main():
    # Constants
    kb = 8.617333262e-5  # Boltzmann constant in eV/K
    # Default parameters
    T = 553  # Temperature in Kelvin
    Emc = 0.172  # Migration energy
    desired_ratio = 0.65  # Desired bias ratio

    # Compute Ema
    Ema = compute_factor(desired_ratio, T, Emc)
    print(f"Em_a: {Ema:.6f} eV")
    # Compute diffusion coefficients
    Dc = 8.1882e-10 * np.exp(-Emc / (kb * T))  # Cation diffusion coefficient
    Da = 8.1882e-10 * np.exp(-Ema / (kb * T))  # Anion diffusion coefficient
    # Calculate bias ratio and effective diffusion coefficient
    bias_ratio = (Dc / Da) ** (1 / 6)
    effective_diffusion_coefficient = Dc ** (1 / 3) * Da ** (2 / 3)

    print(f"Bias Ratio: {bias_ratio:.6f}")
    print(f"Effective Diffusion Coefficient: {effective_diffusion_coefficient:.6e} m^2/s")

#    print( ( (8.1882e-10*np.exp(-0.172/(kb*T))) / (8.1882e-10*np.exp(-0.049/(kb*T))) ) ** (1 / 6)  )
#    print(  (8.1882e-10*np.exp(-0.172/(kb*T)))**(1/3) * (8.1882e-10*np.exp(-0.049/(kb*T)))**(2/3)   )
if __name__ == "__main__":
    main()
