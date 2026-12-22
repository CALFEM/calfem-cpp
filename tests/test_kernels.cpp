//
// Low-level element kernels (calfem/kernels/): agreement with a straightforward dense
// implementation and with the soli8e/soli8s wrappers.
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

using namespace calfem;
using Catch::Matchers::WithinRel;

namespace {

using RowMajor = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// A distorted brick (unit cube with perturbed corners)
void distortedBrick(double xe[24])
{
    const double base[24] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
    const double pert[24] = {0.05,  -0.02, 0.01, 0.10,  0.03, -0.04, -0.03, 0.08,  0.02, 0.02, -0.06, 0.05,
                             -0.04, 0.01,  0.07, 0.06,  -0.05, 0.02, 0.09, 0.04, -0.03, -0.01, 0.03, 0.06};
    for (int i = 0; i < 24; i++)
        xe[i] = 2.0 * base[i] + pert[i];
}

// Dense reference: Ke = sum B^T D B detJ w with B formed explicitly (CALFEM strain order
// [xx, yy, zz, xy, xz, yz]) and Gauss points from the kernel.
Matrix denseSoli8e(const double xe[24], const Matrix &D, int ir)
{
    Matrix coords(8, 3);
    for (int k = 0; k < 8; k++)
        for (int c = 0; c < 3; c++)
            coords(k, c) = xe[3 * k + c];

    Matrix Ke = Matrix::Zero(24, 24);
    for (int g = 0; g < kernels::soli8_ngp(ir); g++)
    {
        double xsi, eta, zet, w;
        kernels::soli8_gauss_point(ir, g, xsi, eta, zet, w);

        double dNr_[3][8];
        kernels::brick8_dshape(xsi, eta, zet, dNr_);
        Matrix dNr(3, 8);
        for (int d = 0; d < 3; d++)
            for (int k = 0; k < 8; k++)
                dNr(d, k) = dNr_[d][k];

        Matrix JT = dNr * coords;
        Matrix dNx = JT.inverse() * dNr;

        Matrix B = Matrix::Zero(6, 24);
        for (int k = 0; k < 8; k++)
        {
            B(0, 3 * k) = dNx(0, k);
            B(1, 3 * k + 1) = dNx(1, k);
            B(2, 3 * k + 2) = dNx(2, k);
            B(3, 3 * k) = dNx(1, k);
            B(3, 3 * k + 1) = dNx(0, k);
            B(4, 3 * k) = dNx(2, k);
            B(4, 3 * k + 2) = dNx(0, k);
            B(5, 3 * k + 1) = dNx(2, k);
            B(5, 3 * k + 2) = dNx(1, k);
        }
        Ke += B.transpose() * D * B * JT.determinant() * w;
    }
    return Ke;
}

void toArray(const Matrix &D, double Dr[36])
{
    for (int r = 0; r < 6; r++)
        for (int c = 0; c < 6; c++)
            Dr[6 * r + c] = D(r, c);
}

} // namespace

TEST_CASE("kernels::soli8e: matches a dense implementation", "[kernels]")
{
    double xe[24];
    distortedBrick(xe);

    // A general (non-symmetric) material matrix checks that no symmetry is assumed
    Matrix D = hooke(4, 210e9, 0.3);
    D(0, 5) += 1e9;
    D(4, 1) -= 2e9;
    double Dr[36];
    toArray(D, Dr);

    for (int ir = 1; ir <= 3; ir++)
    {
        RowMajor Ke(24, 24);
        double detMin = kernels::soli8e(xe, Dr, ir, Ke.data());
        Matrix ref = denseSoli8e(xe, D, ir);

        CHECK(detMin > 0.0);
        CHECK((Matrix(Ke) - ref).cwiseAbs().maxCoeff() < 1e-12 * ref.cwiseAbs().maxCoeff());
    }
}

TEST_CASE("kernels::soli8e: load vector, rigid body modes, inverted element", "[kernels]")
{
    double xe[24];
    distortedBrick(xe);
    double Dr[36];
    toArray(hooke(4, 210e9, 0.3), Dr);

    RowMajor Ke(24, 24);
    double fe[24], eq[3] = {1.0, -2.0, 3.0};
    kernels::soli8e(xe, Dr, 2, Ke.data(), eq, fe);

    // Total load = eq * volume: the same volume for every component, and the same with the
    // 3 x 3 x 3 rule (detJ is quadratic per direction, so 2 x 2 x 2 is already exact)
    RowMajor K3(24, 24);
    double fe3[24];
    kernels::soli8e(xe, Dr, 3, K3.data(), eq, fe3);
    double volume[3];
    for (int c = 0; c < 3; c++)
    {
        double s2 = 0.0, s3 = 0.0;
        for (int k = 0; k < 8; k++)
        {
            s2 += fe[3 * k + c];
            s3 += fe3[3 * k + c];
        }
        CHECK_THAT(s2, WithinRel(s3, 1e-12));
        volume[c] = s2 / eq[c];
    }
    CHECK_THAT(volume[1], WithinRel(volume[0], 1e-12));
    CHECK_THAT(volume[2], WithinRel(volume[0], 1e-12));

    // Rigid rotation about z: u = -y, v = x
    ColVec rot(24);
    for (int k = 0; k < 8; k++)
    {
        rot(3 * k) = -xe[3 * k + 1];
        rot(3 * k + 1) = xe[3 * k];
        rot(3 * k + 2) = 0.0;
    }
    Matrix K = Ke;
    CHECK((K * rot).cwiseAbs().maxCoeff() < 1e-12 * K.cwiseAbs().maxCoeff());

    // Swapping bottom and top nodes inverts the element
    double inv[24];
    for (int k = 0; k < 4; k++)
        for (int c = 0; c < 3; c++)
        {
            inv[3 * k + c] = xe[3 * (k + 4) + c];
            inv[3 * (k + 4) + c] = xe[3 * k + c];
        }
    CHECK(kernels::soli8e(inv, Dr, 2, Ke.data()) < 0.0);

    // Unsupported rule: nothing integrated
    CHECK(kernels::soli8_ngp(4) == 0);
    CHECK(kernels::soli8e(xe, Dr, 4, Ke.data()) == 0.0);
    CHECK(Matrix(Ke).cwiseAbs().maxCoeff() == 0.0);
}

TEST_CASE("kernels::soli8s: matches soli8s and K u", "[kernels]")
{
    double xe[24];
    distortedBrick(xe);
    Matrix D = hooke(4, 70e9, 0.33);
    double Dr[36];
    toArray(D, Dr);

    RowVec ex(8), ey(8), ez(8), ed(24);
    for (int k = 0; k < 8; k++)
    {
        ex(k) = xe[3 * k];
        ey(k) = xe[3 * k + 1];
        ez(k) = xe[3 * k + 2];
    }
    for (int i = 0; i < 24; i++)
        ed(i) = 1e-4 * std::sin(1.0 + i);

    RowVec ep(1);
    ep << 2;
    auto [et, es, eci] = soli8s(ex, ey, ez, ep, D, ed);

    double u[24], et2[48], es2[48], eci2[24];
    for (int i = 0; i < 24; i++)
        u[i] = ed(i);
    kernels::soli8s(xe, Dr, 2, u, et2, es2, eci2);

    for (int g = 0; g < 8; g++)
    {
        for (int r = 0; r < 6; r++)
        {
            CHECK(et(g, r) == et2[6 * g + r]);
            CHECK(es(g, r) == es2[6 * g + r]);
        }
        for (int c = 0; c < 3; c++)
            CHECK(eci(g, c) == eci2[3 * g + c]);
    }

    // Internal work: u^T K u = sum es . et detJ w
    Matrix Ke = soli8e(ex, ey, ez, ep, D);
    double work = ed * Ke * ed.transpose();

    double sum = 0.0;
    for (int g = 0; g < 8; g++)
    {
        double xsi, eta, zet, w, dNx[3][8];
        kernels::soli8_gauss_point(2, g, xsi, eta, zet, w);
        double detJ = kernels::brick8_gradients(xe, xsi, eta, zet, dNx);
        sum += es.row(g).dot(et.row(g)) * detJ * w;
    }
    CHECK_THAT(sum, WithinRel(work, 1e-10));
}

TEST_CASE("kernels::soli8_apply and soli8_diag: match Ke u and diag(Ke)", "[kernels]")
{
    double xe[24];
    distortedBrick(xe);
    double Dr[36];
    toArray(hooke(4, 210e9, 0.3), Dr);

    double u[24];
    for (int i = 0; i < 24; i++)
        u[i] = std::sin(1.0 + 0.7 * i) * 1e-3;

    for (int ir = 1; ir <= 3; ir++)
    {
        RowMajor Ke(24, 24);
        double detK = kernels::soli8e(xe, Dr, ir, Ke.data());

        double y[24], d[24];
        CHECK(kernels::soli8_apply(xe, Dr, ir, u, y) == detK);
        CHECK(kernels::soli8_diag(xe, Dr, ir, d) == detK);

        double scale = Ke.cwiseAbs().maxCoeff();
        for (int i = 0; i < 24; i++)
        {
            double ref = 0.0;
            for (int j = 0; j < 24; j++)
                ref += Ke(i, j) * u[j];
            CHECK(std::abs(y[i] - ref) < 1e-12 * scale * 1e-3);
            CHECK_THAT(d[i], WithinRel(Ke(i, i), 1e-12));
        }
    }
}
