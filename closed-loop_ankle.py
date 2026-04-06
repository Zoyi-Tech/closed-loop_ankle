import numpy as np
from scipy.optimize import fsolve


class ParallelAnkle:
    def __init__(self, l1, d1, h1, h2, t1_sign=1, t2_sign=-1):
        self.l1 = l1
        self.d1 = d1
        self.h1 = h1
        self.h2 = h2

        self.t1_sign = t1_sign
        self.t2_sign = t2_sign

    def forward(self, t1: float, t2: float) -> tuple[float, float]:
        """
        Forward kinematics calculate the pitch and roll angles from the input
        angles of the upper and lower motors.

        Parameters
        ----------
        t1 : float
            theta_upper is the position of the upper motor
        t2 : float
            theta_lower is the position of the lower motor

        Returns
        -------
        tuple[float, float]
            theta_p, theta_r: the pitch and roll angles
        """
        def equations(vars):
            # tp = theta_p, tr = theta_r
            tp, tr = vars

            # equation 1: ||FD||^2 = h1^2
            eq1 = (-self.l1*np.cos(tp) + self.l1*np.cos(t1))**2 \
                    + (-self.d1*np.cos(tr) + self.d1)**2 \
                    + (self.l1*np.sin(tp) - self.d1*np.sin(tr) - (self.h1 + self.l1*np.sin(t1)))**2 \
                    - self.h1**2

            # equation 2: ||EC||^2 = h2^2
            eq2 = (-self.l1*np.cos(tp) + self.l1*np.cos(t2))**2 \
                    + (self.d1*np.cos(tr) - self.d1)**2 \
                    + (self.l1*np.sin(tp) + self.d1*np.sin(tr) - (self.h2 - self.l1*np.sin(t2)))**2 \
                    - self.h2**2

            return [eq1, eq2]

        # solve the theta_p and theta_r with the initial guess of [0.0, 0.0]
        return fsolve(equations, [0.0, 0.0])

    def inverse(self, tp: float, tr: float) -> tuple[float, float]:
        """
        Inverse kinematics calculate the positions of the upper and lower
        motors from the pitch and roll angles.

        Parameters
        ----------
        tp : float
            tp is the pitch angle
        tr : float
            tr is the roll angle

        Returns
        -------
        tuple[float, float]
            t1, t2: the positions of the upper and lower motors
        """
        # Calculate the position of the upper motor
        A1 = -2 * self.l1**2 * np.cos(tp)
        B1 = -2 * self.l1 \
            * (self.l1 * np.sin(tp) - self.d1 * np.sin(tr) - self.h1)
        C1 = self.h1**2 \
            - (-self.l1 * np.cos(tp))**2 \
            - self.l1**2 \
            -(-self.d1 * np.cos(tr) + self.d1)**2 \
            - (self.l1 * np.sin(tp) - self.d1 * np.sin(tr) - self.h1)**2

        # Calculate the position of the lower motor
        A2 = -2 * self.l1**2 * np.cos(tp)
        B2 = -2 * self.l1 \
            * (self.l1 * np.sin(tp) + self.d1 * np.sin(tr) - self.h2)
        C2 = self.h2**2 \
            - (-self.l1 * np.cos(tp))**2 \
            - self.l1**2 \
            - (self.d1 * np.cos(tr) - self.d1)**2 \
            - (self.l1 * np.sin(tp) + self.d1 * np.sin(tr) - self.h2)**2

        def solve(A, B, C):
            # Check if the solution is valid
            denom = np.sqrt(A**2 + B**2)
            if abs(C) > denom:
                return None

            phi = np.arctan2(B, A)
            alpha = np.arccos(C / denom)

            if -1.5708 < phi - alpha < 1.5708:
                return phi - alpha

            return phi + alpha

        return solve(A1, B1, C1) * self.t1_sign, solve(A2, B2, C2) * self.t2_sign

    def jacobian(self, t1: float, t2: float, tp: float, tr: float) -> np.ndarray:
        """
        Calculate the Jacobian matrix of the parallel ankle.

        Parameters
        ----------
        t1 : float
            t1 is the position of the upper motor
        t2 : float
            t2 is the position of the lower motor
        tp : float
            tp is the pitch angle
        tr : float
            tr is the roll angle

        Returns
        -------
        np.ndarray
            Jacobian matrix of the parallel ankle
        """
        # 1. Calculate the coordinate difference Delta
        dx1 = -self.l1*np.cos(tp) + self.l1*np.cos(t1)
        dy1 = -self.d1*np.cos(tr) + self.d1
        dz1 = self.l1*np.sin(tp) - self.d1*np.sin(tr) - self.h1 - self.l1*np.sin(t1)

        dx2 = -self.l1*np.cos(tp) + self.l1*np.cos(t2)
        dy2 = self.d1*np.cos(tr) - self.d1
        dz2 = self.l1*np.sin(tp) + self.d1*np.sin(tr) - self.h2 + self.l1*np.sin(t2)

        # 2. Build Jx (2x2)
        df1_dtp = 2*dx1*(self.l1*np.sin(tp)) + 2*dz1*(self.l1*np.cos(tp))
        df1_dtr = 2*dy1*(self.d1*np.sin(tr)) + 2*dz1*(-self.d1*np.cos(tr))
        df2_dtp = 2*dx2*(self.l1*np.sin(tp)) + 2*dz2*(self.l1*np.cos(tp))
        df2_dtr = 2*dy2*(-self.d1*np.sin(tr)) + 2*dz2*(self.d1*np.cos(tr))

        Jx = np.array([[df1_dtp, df1_dtr],
                    [df2_dtp, df2_dtr]])

        # 3. Build Jq (2x2 diagonal matrix)
        df1_dt1 = 2*dx1*(-self.l1*np.sin(t1)) + 2*dz1*(-self.l1*np.cos(t1))
        df2_dt2 = 2*dx2*(-self.l1*np.sin(t2)) + 2*dz2*(self.l1*np.cos(t2))

        Jq = np.diag([df1_dt1, df2_dt2])

        # 4. Calculate the final Jacobian matrix J = -inv(Jx) @ Jq
        try:
            J = -np.linalg.inv(Jx) @ Jq
            return J
        except np.linalg.LinAlgError:
            return None # Singular pose


if __name__ == "__main__":
    # unit: mm
    l1 = 60
    d1 = 21.77
    h1 = 260
    h2 = 185
    robot = ParallelAnkle(l1, d1, h1, h2)

    # Define the test data: t1, t2, tp, tr
    theta_list = [
        (np.radians(5), np.radians(-5), np.radians(5), np.radians(0)),
        (np.radians(-10), np.radians(10), np.radians(-10), np.radians(0)),
        (np.radians(-15), np.radians(10), np.radians(-12.49), np.radians(6.68)),
        (np.radians(-10), np.radians(15), np.radians(-12.49), np.radians(-6.68)),
        (np.radians(20), np.radians(-10), np.radians(14.94), np.radians(-13.44)),
        (np.radians(20), np.radians(-25), np.radians(22.48), np.radians(6.68)),
        (np.radians(-30), np.radians(35), np.radians(-32.47), np.radians(-6.68)),
        (np.radians(40), np.radians(-35), np.radians(37.46), np.radians(-6.68)),
        (np.radians(-40), np.radians(35), np.radians(-37.46), np.radians(6.68)),
    ]

    print("Test forward kinematics")
    for t1, t2, tp, tr in theta_list:
        tp_calc, tr_calc = robot.forward(t1, t2)

        print("-" * 50)

        res = "✅" if np.abs(tp - tp_calc) < np.radians(5.0) else "❌"
        print(f"{res} Ground truth pitch: {np.degrees(tp):.2f}, calculated pitch: {np.degrees(tp_calc):.2f}")

        res = "✅" if np.abs(tr - tr_calc) < np.radians(5.0) and res == "✅" else "❌"
        print(f"{res} Ground truth roll: {np.degrees(tr):.2f}, calculated roll: {np.degrees(tr_calc):.2f}")

    print("Test inverse kinematics")
    for t1, t2, tp, tr in theta_list:
        t1_calc, t2_calc = robot.inverse(tp, tr)

        print("-" * 50)

        res = "✅" if np.abs(t1 - t1_calc) < np.radians(5.0) else "❌"
        print(f"{res} Ground truth upper motor: {np.degrees(t1):.2f}, calculated upper motor: {np.degrees(t1_calc):.2f}")

        res = "✅" if np.abs(t2 - t2_calc) < np.radians(5.0) and res == "✅" else "❌"
        print(f"{res} Ground truth lower motor: {np.degrees(t2):.2f}, calculated lower motor: {np.degrees(t2_calc):.2f}")

    print("Test Jacobian matrix")
    for t1, t2, tp, tr in theta_list:
        J = robot.jacobian(t1, t2, tp, tr)
        print("-" * 50)
        print(f"Jacobian matrix: {J}")
