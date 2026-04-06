//#include <Eigen/Dense>
#include "eigen/Eigen"
#include <iostream>
#include <cmath>
#include <tuple>
#include <iomanip>
#include <vector>

using namespace Eigen;
using namespace std;

const double PI = 3.14159265358979323846;
const double EPS = 1e-8;
const int MAX_ITER = 100;

class ParallelAnkle {
private:
    double l1, d1, h1, h2;
    double t1_sign, t2_sign;

public:
    ParallelAnkle(double l1, double d1, double h1, double h2,
                 double t1_sign = 1.0, double t2_sign = -1.0)
        : l1(l1), d1(d1), h1(h1), h2(h2),
          t1_sign(t1_sign), t2_sign(t2_sign) {}

    /**
     * 正运动学求解：由电机角度计算俯仰角和横滚角
     * 使用牛顿迭代法求解非线性方程组
     */
    tuple<double, double> forward(double t1, double t2) {
        Vector2d x(0.0, 0.0); // 初始猜测值 [tp, tr]
        //Vector2d x(-0.6981317, 0.6108652382); // 初始猜测值 [tp, tr]

        for (int iter = 0; iter < MAX_ITER; ++iter) {
            // 计算残差
            Vector2d f = equations(x(0), x(1), t1, t2);

            // 检查收敛
            if (f.norm() < EPS) break;

            // 计算雅可比矩阵
            Matrix2d J = jacobian_forward(x(0), x(1), t1, t2);

            // 求解线性方程组 J*dx = -f
            Vector2d dx = J.lu().solve(-f);
            x += dx;
        }

        return {x(0), x(1)};
    }

    /**
     * 逆运动学求解：由俯仰角和横滚角计算电机角度
     */
    tuple<double, double> inverse(double tp, double tr) {
        // 计算上电机参数
        double A1 = -2 * l1 * l1 * cos(tp);
        double B1 = -2 * l1 * (l1 * sin(tp) - d1 * sin(tr) - h1);
        double C1 = h1 * h1
                  - pow(-l1 * cos(tp), 2)
                  - l1 * l1
                  - pow(-d1 * cos(tr) + d1, 2)
                  - pow(l1 * sin(tp) - d1 * sin(tr) - h1, 2);

        // 计算下电机参数
        double A2 = -2 * l1 * l1 * cos(tp);
        double B2 = -2 * l1 * (l1 * sin(tp) + d1 * sin(tr) - h2);
        double C2 = h2 * h2
                  - pow(-l1 * cos(tp), 2)
                  - l1 * l1
                  - pow(d1 * cos(tr) - d1, 2)
                  - pow(l1 * sin(tp) + d1 * sin(tr) - h2, 2);

        auto solve = [](double A, double B, double C) -> double {
            double denom = sqrt(A*A + B*B);
            if (denom < EPS) return 0.0;

            if (abs(C) > denom + EPS) return NAN; // 无解

            double phi = atan2(B, A);
            double alpha = acos(max(-1.0, min(1.0, C / denom))); // 防止数值问题

            if (-1.5708 < phi - alpha && phi - alpha < 1.5708) {
                return phi - alpha;
            } else {
                return phi + alpha;
            }
        };

        double t1 = solve(A1, B1, C1) * t1_sign;
        double t2 = solve(A2, B2, C2) * t2_sign;

        return {t1, t2};
    }

    /**
     * 计算雅可比矩阵
     */
    Matrix2d jacobian(double t1, double t2, double tp, double tr) {
        // 计算坐标差
        double dx1 = -l1 * cos(tp) + l1 * cos(t1);
        double dy1 = -d1 * cos(tr) + d1;
        double dz1 = l1 * sin(tp) - d1 * sin(tr) - h1 - l1 * sin(t1);

        double dx2 = -l1 * cos(tp) + l1 * cos(t2);
        double dy2 = d1 * cos(tr) - d1;
        double dz2 = l1 * sin(tp) + d1 * sin(tr) - h2 + l1 * sin(t2);

        // 构建Jx矩阵
        double df1_dtp = 2 * dx1 * (l1 * sin(tp)) + 2 * dz1 * (l1 * cos(tp));
        double df1_dtr = 2 * dy1 * (d1 * sin(tr)) + 2 * dz1 * (-d1 * cos(tr));
        double df2_dtp = 2 * dx2 * (l1 * sin(tp)) + 2 * dz2 * (l1 * cos(tp));
        double df2_dtr = 2 * dy2 * (-d1 * sin(tr)) + 2 * dz2 * (d1 * cos(tr));

        Matrix2d Jx;
        Jx << df1_dtp, df1_dtr,
              df2_dtp, df2_dtr;

        // 构建Jq矩阵（对角矩阵）
        double df1_dt1 = 2 * dx1 * (-l1 * sin(t1)) + 2 * dz1 * (-l1 * cos(t1));
        double df2_dt2 = 2 * dx2 * (-l1 * sin(t2)) + 2 * dz2 * (l1 * cos(t2));

        Matrix2d Jq = Matrix2d::Zero();
        Jq(0, 0) = df1_dt1;
        Jq(1, 1) = df2_dt2;

        // 计算最终雅可比矩阵 J = -inv(Jx) * Jq
        try {
            return -Jx.inverse() * Jq;
        } catch (...) {
            return Matrix2d::Zero(); // 奇异姿态返回零矩阵
        }
    }

private:
    /**
     * 正运动学方程组
     */
    Vector2d equations(double tp, double tr, double t1, double t2) {
        Vector2d res;

        // 方程1: ||FD||^2 = h1^2
        res(0) = pow(-l1 * cos(tp) + l1 * cos(t1), 2)
               + pow(-d1 * cos(tr) + d1, 2)
               + pow(l1 * sin(tp) - d1 * sin(tr) - (h1 + l1 * sin(t1)), 2)
               - h1 * h1;

        // 方程2: ||EC||^2 = h2^2
        res(1) = pow(-l1 * cos(tp) + l1 * cos(t2), 2)
               + pow(d1 * cos(tr) - d1, 2)
               + pow(l1 * sin(tp) + d1 * sin(tr) - (h2 - l1 * sin(t2)), 2)
               - h2 * h2;

        return res;
    }

    /**
     * 正运动学求解用的雅可比矩阵
     */
    Matrix2d jacobian_forward(double tp, double tr, double t1, double t2) {
        Matrix2d J;
        double dx1 = -l1 * cos(tp) + l1 * cos(t1);
        double dy1 = -d1 * cos(tr) + d1;
        double dz1 = l1 * sin(tp) - d1 * sin(tr) - (h1 + l1 * sin(t1));

        double dx2 = -l1 * cos(tp) + l1 * cos(t2);
        double dy2 = d1 * cos(tr) - d1;
        double dz2 = l1 * sin(tp) + d1 * sin(tr) - (h2 - l1 * sin(t2));

        // 计算偏导数
        J(0, 0) = 2 * dx1 * l1 * sin(tp) + 2 * dz1 * l1 * cos(tp); // df1/dtp
        J(0, 1) = 2 * dy1 * d1 * sin(tr) + 2 * dz1 * (-d1 * cos(tr)); // df1/dtr
        J(1, 0) = 2 * dx2 * l1 * sin(tp) + 2 * dz2 * l1 * cos(tp); // df2/dtp
        J(1, 1) = 2 * dy2 * (-d1 * sin(tr)) + 2 * dz2 * d1 * cos(tr); // df2/dtr

        return J;
    }
};

// 角度转弧度
double deg2rad(double deg) {
    return deg * PI / 180.0;
}

// 弧度转角度
double rad2deg(double rad) {
    return rad * 180.0 / PI;
}

int main() {
    // 初始化参数 (单位: mm)
    double l1 = 60;
    double d1 = 21.77;
    double h1 = 260;
    double h2 = 185;
    ParallelAnkle robot(l1, d1, h1, h2);

    //测试数据: t1, t2, tp, tr (角度)
    vector<tuple<double, double, double, double>> theta_list = {
        {5, -5, 5, 0},
        {-10, 10, -10, 0},
        {-15, 10, -12.49, 6.68},
        {-10, 15, -12.49, -6.68},
        {20, -10, 14.94, -13.44},
        {20, -25, 22.48, 6.68},
        {-30, 35, -32.47, -6.68},
        {40, -35, 37.46, 6.68},
        {-40, 35, -37.46, 6.68},
    };

    // 转换为弧度
    vector<tuple<double, double, double, double>> theta_rad_list;
    for (auto& t : theta_list) {
        theta_rad_list.emplace_back(
            deg2rad(get<0>(t)),
            deg2rad(get<1>(t)),
            deg2rad(get<2>(t)),
            deg2rad(get<3>(t))
        );
    }

    cout << "Test Kinematics" << endl;
    for (auto& t : theta_rad_list) {
        double t1 = get<0>(t);
        double t2 = get<1>(t);
        double tp_true = get<2>(t);
        double tr_true = get<3>(t);

        auto [tp_calc, tr_calc] = robot.forward(t1, t2);

        cout << string(50, '-') << endl;
        bool tp_ok = abs(tp_true - tp_calc) < deg2rad(0.5);
        bool tr_ok = abs(tr_true - tr_calc) < deg2rad(0.5);

        cout << (tp_ok ? "YES" : "NO") << " Real pitch angle: " << fixed << setprecision(2) << rad2deg(tp_true)
             << ", Calculate pitch angle: " << rad2deg(tp_calc) << endl;
        cout << (tr_ok ? "YES" : "NO") << " Real roll angle: " << fixed << setprecision(2) << rad2deg(tr_true)
             << ", Calculate roll angle: " << rad2deg(tr_calc) << endl;
    }

    cout << "\n Test inverse kinematics" << endl;
    for (auto& t : theta_rad_list) {
        double t1_true = get<0>(t);
        double t2_true = get<1>(t);
        double tp = get<2>(t);
        double tr = get<3>(t);

        auto [t1_calc, t2_calc] = robot.inverse(tp, tr);

        cout << string(50, '-') << endl;
        bool t1_ok = abs(t1_true - t1_calc) < deg2rad(0.5);
        bool t2_ok = abs(t2_true - t2_calc) < deg2rad(0.5);

        cout << (t1_ok ? "YES" : "NO") << " Real upper motor: " << fixed << setprecision(2) << rad2deg(t1_true)
             << ", Calculate upper motor: " << rad2deg(t1_calc) << endl;
        cout << (t2_ok ? "YES" : "NO") << " Real down motor: " << fixed << setprecision(2) << rad2deg(t2_true)
             << ", Calculate down Motor: " << rad2deg(t2_calc) << endl;
    }

    cout << "\n Test jacobian" << endl;
    for (auto& t : theta_rad_list) {
        double t1 = get<0>(t);
        double t2 = get<1>(t);
        double tp = get<2>(t);
        double tr = get<3>(t);

        Matrix2d J = robot.jacobian(t1, t2, tp, tr);

        cout << string(50, '-') << endl;
        cout << "Jacobian Matrix:" << endl;
        cout << fixed << setprecision(4) << J << endl;
    }

    return 0;
}
