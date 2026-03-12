import precice

print(getattr(precice, "__version__", "versão não disponível no módulo"))

try:
    from precice import Participant
except ImportError:
    from precice import Interface as Participant


class MassSpringPrecice:
    def __init__(self, m, k1, k2, u0, u_dot0, dt=0.001):
        """
        Initialize a spring-mass-spring system.

        Parameters:
        - m: mass
        - k1: left spring constant
        - k2: right spring constant
        - u0: initial position
        - u_dot0: initial velocity
        - dt: time step for integration
        """
        self.m = m
        self.k1 = k1
        self.k2 = k2
        self.u = u0
        self.u_dot = u_dot0
        self.dt = dt

        self.u_dot_history = [u_dot0]
        self.u_history = [u0]
        self.time_history = [0.0]

    def update(self, F_ext=0.0):
        """
        Update the velocity and position of the mass given an external force.
        Uses simple Euler integration.

        Parameters:
        - F_ext: external force applied to the mass
        """
        # Calculate spring forces: F = -k1*u - k2*u + F_ext
        F_spring = -self.k1 * self.u - self.k2 * self.u
        F_total = F_spring + F_ext

        # Acceleration: a = F/m
        u_ddot = F_total / self.m

        # Update velocity and position using Euler method
        self.u_dot += u_ddot * self.dt
        self.u += self.u_dot * self.dt

        self.u_history.append(self.u)
        self.u_dot_history.append(self.u_dot)
        self.time_history.append(self.time_history[-1] + self.dt)

        return self.u, self.u_dot


participant_name = "MassSpringParticipant"
configuration_file_name = "./spring_mass/precice-config.xml"
rank = 0
size = 1
computed_timestep_size = 0.001
participant = Participant(participant_name, configuration_file_name, rank, size)
participant.initialize()
participant.advance(computed_timestep_size)
participant.finalize()
