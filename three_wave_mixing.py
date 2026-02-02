"""
Three-Wave Mixing Simulation

This script simulates the three-wave mixing process in nonlinear optics.
When two pump beams with different frequencies (ω1 and ω2) interact in a 
nonlinear crystal, they generate a third wave with frequency ω3 = ω1 ± ω2.

The simulation solves the coupled wave equations for the three interacting fields.
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


class ThreeWaveMixing:
    """
    Three-Wave Mixing Simulator
    
    Solves the coupled wave equations for three interacting optical fields
    in a nonlinear medium.
    """
    
    def __init__(self, kappa1, kappa2, kappa3, delta_k):
        """
        Initialize the three-wave mixing simulator.
        
        Parameters:
        -----------
        kappa1 : float
            Coupling coefficient for wave 1 (1/m)
        kappa2 : float
            Coupling coefficient for wave 2 (1/m)
        kappa3 : float
            Coupling coefficient for wave 3 (1/m)
        delta_k : float
            Phase mismatch Δk = k3 - k1 - k2 (1/m)
        """
        self.kappa1 = kappa1
        self.kappa2 = kappa2
        self.kappa3 = kappa3
        self.delta_k = delta_k
    
    def coupled_equations(self, z, y):
        """
        Coupled wave equations for three-wave mixing.
        
        The equations describe the evolution of three complex field amplitudes:
        dA1/dz = -i*kappa1*A2*A3*exp(-i*Δk*z)
        dA2/dz = -i*kappa2*A1*A3*exp(-i*Δk*z)
        dA3/dz = -i*kappa3*A1*A2*exp(i*Δk*z)
        
        Parameters:
        -----------
        z : float
            Propagation distance (m)
        y : array
            State vector [Re(A1), Im(A1), Re(A2), Im(A2), Re(A3), Im(A3)]
        
        Returns:
        --------
        dydt : array
            Derivatives of the state vector
        """
        # Extract real and imaginary parts of the complex amplitudes
        A1 = y[0] + 1j * y[1]
        A2 = y[2] + 1j * y[3]
        A3 = y[4] + 1j * y[5]
        
        # Phase mismatch factor
        phase_factor = np.exp(-1j * self.delta_k * z)
        
        # Coupled wave equations
        dA1_dz = -1j * self.kappa1 * A2 * np.conj(A3) * phase_factor
        dA2_dz = -1j * self.kappa2 * A1 * np.conj(A3) * phase_factor
        dA3_dz = -1j * self.kappa3 * A1 * A2 * np.conj(phase_factor)
        
        # Return derivatives as real array
        return [
            dA1_dz.real, dA1_dz.imag,
            dA2_dz.real, dA2_dz.imag,
            dA3_dz.real, dA3_dz.imag
        ]
    
    def solve(self, A1_0, A2_0, A3_0, z_max, num_points=1000):
        """
        Solve the coupled wave equations.
        
        Parameters:
        -----------
        A1_0 : complex
            Initial amplitude of wave 1
        A2_0 : complex
            Initial amplitude of wave 2
        A3_0 : complex
            Initial amplitude of wave 3
        z_max : float
            Maximum propagation distance (m)
        num_points : int
            Number of points in the solution
        
        Returns:
        --------
        z : array
            Propagation distance array
        A1, A2, A3 : arrays
            Complex amplitudes of the three waves
        """
        # Initial conditions as real array
        y0 = [A1_0.real, A1_0.imag, A2_0.real, A2_0.imag, A3_0.real, A3_0.imag]
        
        # Propagation distance array
        z_span = (0, z_max)
        z_eval = np.linspace(0, z_max, num_points)
        
        # Solve the ODE system
        solution = solve_ivp(
            self.coupled_equations,
            z_span,
            y0,
            t_eval=z_eval,
            method='RK45',
            rtol=1e-8,
            atol=1e-10
        )
        
        # Extract solution
        z = solution.t
        y = solution.y
        
        # Reconstruct complex amplitudes
        A1 = y[0] + 1j * y[1]
        A2 = y[2] + 1j * y[3]
        A3 = y[4] + 1j * y[5]
        
        return z, A1, A2, A3
    
    def plot_results(self, z, A1, A2, A3):
        """
        Plot the intensity evolution of the three waves.
        
        Parameters:
        -----------
        z : array
            Propagation distance array (m)
        A1, A2, A3 : arrays
            Complex amplitudes of the three waves
        """
        # Calculate intensities (proportional to |A|^2)
        I1 = np.abs(A1)**2
        I2 = np.abs(A2)**2
        I3 = np.abs(A3)**2
        
        # Create plot
        plt.figure(figsize=(10, 6))
        plt.plot(z * 1000, I1, 'b-', linewidth=2, label='Wave 1 (ω₁)')
        plt.plot(z * 1000, I2, 'r-', linewidth=2, label='Wave 2 (ω₂)')
        plt.plot(z * 1000, I3, 'g-', linewidth=2, label='Wave 3 (ω₃ = ω₁ + ω₂)')
        
        # Use logarithmic scale for better visualization of different magnitudes
        plt.yscale('log')
        
        plt.xlabel('Propagation Distance (mm)', fontsize=12)
        plt.ylabel('Intensity (a.u.) [Log Scale]', fontsize=12)
        plt.title('Three-Wave Mixing: Intensity Evolution', fontsize=14, fontweight='bold')
        plt.legend(fontsize=11)
        plt.grid(True, alpha=0.3, which='both')  # Show grid for both major and minor ticks
        plt.tight_layout()
        
        return plt.gcf()


def main():
    """
    Main function to run the three-wave mixing simulation.
    """
    print("=" * 60)
    print("Three-Wave Mixing Simulation")
    print("=" * 60)
    
    # Simulation parameters
    kappa1 = 1.0      # Coupling coefficient for wave 1 (1/m)
    kappa2 = 1.0      # Coupling coefficient for wave 2 (1/m)
    kappa3 = 1.0      # Coupling coefficient for wave 3 (1/m)
    delta_k = 0.0     # Phase mismatch (1/m) - perfect phase matching
    
    # Initial conditions
    A1_0 = 1.2 + 0j   # Initial amplitude of wave 1 (pump)
    A2_0 = 0.8 + 0j   # Initial amplitude of wave 2 (pump)
    A3_0 = 0.01 + 0j  # Initial amplitude of wave 3 (seed)
    
    # Propagation parameters
    z_max = 0.01      # Maximum propagation distance (10 mm)
    num_points = 1000
    
    print(f"\nSimulation Parameters:")
    print(f"  Coupling coefficients: κ₁ = κ₂ = κ₃ = {kappa1} m⁻¹")
    print(f"  Phase mismatch: Δk = {delta_k} m⁻¹")
    print(f"  Initial amplitudes: |A₁| = {abs(A1_0):.2f}, |A₂| = {abs(A2_0):.2f}, |A₃| = {abs(A3_0):.2f}")
    print(f"  Propagation distance: {z_max * 1000:.1f} mm")
    
    # Create simulator and solve
    print("\nSolving coupled wave equations...")
    simulator = ThreeWaveMixing(kappa1, kappa2, kappa3, delta_k)
    z, A1, A2, A3 = simulator.solve(A1_0, A2_0, A3_0, z_max, num_points)
    
    # Calculate final intensities
    I1_final = abs(A1[-1])**2
    I2_final = abs(A2[-1])**2
    I3_final = abs(A3[-1])**2
    
    print(f"\nFinal Intensities:")
    print(f"  Wave 1: {I1_final:.6f}")
    print(f"  Wave 2: {I2_final:.6f}")
    print(f"  Wave 3: {I3_final:.6f}")
    
    # Check energy conservation (Manley-Rowe relations)
    I1_change = abs(A1[-1])**2 - abs(A1_0)**2
    I2_change = abs(A2[-1])**2 - abs(A2_0)**2
    I3_change = abs(A3[-1])**2 - abs(A3_0)**2
    
    print(f"\nEnergy Conservation Check:")
    print(f"  ΔI₁ = {I1_change:.6f}")
    print(f"  ΔI₂ = {I2_change:.6f}")
    print(f"  ΔI₃ = {I3_change:.6f}")
    print(f"  Sum (should be ≈ 0): {I1_change + I2_change - I3_change:.6e}")
    
    # Plot results
    print("\nGenerating plot...")
    fig = simulator.plot_results(z, A1, A2, A3)
    plt.savefig('three_wave_mixing_result.png', dpi=300, bbox_inches='tight')
    print("Plot saved as 'three_wave_mixing_result.png'")
    plt.show()
    
    print("\nSimulation completed successfully!")
    print("=" * 60)


if __name__ == "__main__":
    main()
