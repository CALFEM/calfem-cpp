//
// VTK XML output: .vtu in all three formats read back, .pvtu, cell types and errors
//

#include <calfem/calfem.h>

#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace calfem;

namespace {

std::string readFile(const std::filesystem::path &path)
{
    std::ifstream in(path, std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<unsigned char> decodeBase64(const std::string &s)
{
    auto value = [](char c) -> int {
        if (c >= 'A' && c <= 'Z')
            return c - 'A';
        if (c >= 'a' && c <= 'z')
            return c - 'a' + 26;
        if (c >= '0' && c <= '9')
            return c - '0' + 52;
        if (c == '+')
            return 62;
        if (c == '/')
            return 63;
        return -1;
    };
    std::vector<unsigned char> out;
    std::uint32_t buffer = 0;
    int bits = 0;
    for (char c : s)
    {
        int v = value(c);
        if (v < 0)
            continue; // whitespace and padding
        buffer = (buffer << 6) | static_cast<std::uint32_t>(v);
        bits += 6;
        if (bits >= 8)
        {
            bits -= 8;
            out.push_back(static_cast<unsigned char>((buffer >> bits) & 0xff));
        }
    }
    return out;
}

std::map<std::string, std::string> attributes(const std::string &tag)
{
    std::map<std::string, std::string> attrs;
    std::size_t pos = 0;
    while ((pos = tag.find('=', pos)) != std::string::npos)
    {
        std::size_t nameStart = tag.rfind(' ', pos) + 1;
        std::size_t valueEnd = tag.find('"', pos + 2);
        attrs[tag.substr(nameStart, pos - nameStart)] = tag.substr(pos + 2, valueEnd - pos - 2);
        pos = valueEnd;
    }
    return attrs;
}

struct DataArray {
    std::map<std::string, std::string> attrs;
    std::vector<double> values; // all types converted to double
};

// Minimal reader for the files write_vtu produces: every DataArray by Name, in any format
std::map<std::string, DataArray> readVtu(const std::filesystem::path &path)
{
    std::string file = readFile(path);
    std::map<std::string, DataArray> arrays;

    std::size_t appended = file.find("<AppendedData");
    std::size_t dataStart = appended == std::string::npos ? 0 : file.find('_', appended) + 1;

    std::size_t pos = 0;
    while ((pos = file.find("<DataArray", pos)) != std::string::npos && (appended == std::string::npos || pos < appended))
    {
        std::size_t tagEnd = file.find('>', pos);
        bool selfClosing = file[tagEnd - 1] == '/';
        DataArray a;
        a.attrs = attributes(file.substr(pos, tagEnd - pos - (selfClosing ? 1 : 0)));
        const std::string &type = a.attrs["type"], &format = a.attrs["format"];

        std::vector<unsigned char> bytes;
        if (format == "ascii")
        {
            std::size_t end = file.find("</DataArray>", tagEnd);
            std::istringstream in(file.substr(tagEnd + 1, end - tagEnd - 1));
            double v;
            while (in >> v)
                a.values.push_back(v);
        }
        else
        {
            if (format == "binary")
            {
                std::size_t end = file.find("</DataArray>", tagEnd);
                bytes = decodeBase64(file.substr(tagEnd + 1, end - tagEnd - 1));
            }
            else // appended
            {
                std::size_t offset = std::stoull(a.attrs["offset"]);
                std::uint64_t n;
                std::memcpy(&n, file.data() + dataStart + offset, 8);
                bytes.assign(file.begin() + dataStart + offset, file.begin() + dataStart + offset + 8 + n);
            }
            std::uint64_t n;
            std::memcpy(&n, bytes.data(), 8);
            REQUIRE(n == bytes.size() - 8);
            const unsigned char *p = bytes.data() + 8;
            if (type == "Float64")
                for (std::uint64_t i = 0; i < n / 8; i++)
                {
                    double v;
                    std::memcpy(&v, p + 8 * i, 8);
                    a.values.push_back(v);
                }
            else if (type == "Int64")
                for (std::uint64_t i = 0; i < n / 8; i++)
                {
                    std::int64_t v;
                    std::memcpy(&v, p + 8 * i, 8);
                    a.values.push_back(static_cast<double>(v));
                }
            else
                for (std::uint64_t i = 0; i < n; i++)
                    a.values.push_back(p[i]);
        }
        arrays[a.attrs["Name"]] = a;
        pos = tagEnd;
    }
    return arrays;
}

std::filesystem::path tempFile(const std::string &name)
{
    return std::filesystem::temp_directory_path() / name;
}

} // namespace

TEST_CASE("write_vtu: brick mesh with point and cell data, all formats", "[vtk]")
{
    BoxMesh m = box_mesh(3, 2, 2, 3.0, 1.0, 0.5);
    Eigen::Index nnodes = m.coords.rows(), nel = m.topo.rows();

    Matrix u(nnodes, 3);
    for (Eigen::Index n = 0; n < nnodes; n++)
        for (int c = 0; c < 3; c++)
            u(n, c) = std::sin(0.1 * n + c) / 3.0; // not exactly representable in decimal
    Matrix es(nel, 6);
    for (Eigen::Index e = 0; e < nel; e++)
        for (int r = 0; r < 6; r++)
            es(e, r) = 1e6 * (e + 1) + r / 7.0;
    ColVec seff = es.col(0);

    VtkGrid grid{m.coords, m.topo};
    grid.point_data.push_back({"displacement", u});
    grid.cell_data.push_back({"stress", es, {"xx", "yy", "zz", "xy", "xz", "yz"}});
    grid.cell_data.push_back({"von Mises <&>", seff}); // escaped in the XML

    for (VtkFormat format : {VtkFormat::Ascii, VtkFormat::Binary, VtkFormat::Appended})
    {
        CAPTURE(static_cast<int>(format));
        auto path = tempFile("calfem_test_grid.vtu");
        write_vtu(path.string(), grid, format);
        auto arrays = readVtu(path);

        std::string file = readFile(path);
        CHECK(file.find("NumberOfPoints=\"" + std::to_string(nnodes) + "\"") != std::string::npos);
        CHECK(file.find("NumberOfCells=\"" + std::to_string(nel) + "\"") != std::string::npos);
        CHECK(file.find("Name=\"von Mises &lt;&amp;&gt;\"") != std::string::npos);
        CHECK(file.find("ComponentName3=\"xy\"") != std::string::npos);

        // Points, row by row
        const auto &points = arrays["Points"].values;
        REQUIRE(points.size() == static_cast<std::size_t>(3 * nnodes));
        for (Eigen::Index n = 0; n < nnodes; n++)
            for (int c = 0; c < 3; c++)
                CHECK(points[3 * n + c] == m.coords(n, c));

        // Cells: zero-based connectivity, offsets, hexahedra
        const auto &conn = arrays["connectivity"].values, &offsets = arrays["offsets"].values,
                   &types = arrays["types"].values;
        REQUIRE(conn.size() == static_cast<std::size_t>(8 * nel));
        REQUIRE(offsets.size() == static_cast<std::size_t>(nel));
        REQUIRE(types.size() == static_cast<std::size_t>(nel));
        for (Eigen::Index e = 0; e < nel; e++)
        {
            for (int k = 0; k < 8; k++)
                CHECK(conn[8 * e + k] == m.topo(e, k) - 1);
            CHECK(offsets[e] == 8.0 * (e + 1));
            CHECK(types[e] == 12.0);
        }

        // Data, exactly (17 significant digits in ascii)
        const auto &du = arrays["displacement"].values;
        REQUIRE(du.size() == static_cast<std::size_t>(u.size()));
        CHECK(arrays["displacement"].attrs["NumberOfComponents"] == "3");
        for (Eigen::Index n = 0; n < nnodes; n++)
            for (int c = 0; c < 3; c++)
                CHECK(du[3 * n + c] == u(n, c));

        const auto &ds = arrays["stress"].values;
        REQUIRE(ds.size() == static_cast<std::size_t>(es.size()));
        for (Eigen::Index e = 0; e < nel; e++)
            for (int r = 0; r < 6; r++)
                CHECK(ds[6 * e + r] == es(e, r));

        const auto &dv = arrays["von Mises &lt;&amp;&gt;"].values;
        REQUIRE(dv.size() == static_cast<std::size_t>(nel));
        CHECK(dv.back() == seff(nel - 1));

        std::filesystem::remove(path);
    }
}

TEST_CASE("write_vtu: 2D meshes and cell types", "[vtk]")
{
    // Two quads in the plane, points padded with z = 0
    Matrix coords(6, 2);
    coords << 0, 0, 1, 0, 2, 0, 0, 1, 1, 1, 2, 1;
    IntMatrix quads(2, 4);
    quads << 1, 2, 5, 4, //
        2, 3, 6, 5;

    auto path = tempFile("calfem_test_quads.vtu");
    write_vtu(path.string(), VtkGrid{coords, quads}, VtkFormat::Ascii);
    auto arrays = readVtu(path);
    CHECK(arrays["types"].values == std::vector<double>{9, 9});
    CHECK(arrays["Points"].values[3 * 5 + 0] == 2.0);
    CHECK(arrays["Points"].values[3 * 5 + 2] == 0.0);

    // 4 nodes with 3D points are tetrahedra, unless the type is given
    Matrix coords3 = Matrix::Zero(6, 3);
    coords3.leftCols(2) = coords;
    write_vtu(path.string(), VtkGrid{coords3, quads}, VtkFormat::Ascii);
    CHECK(readVtu(path)["types"].values == std::vector<double>{10, 10});
    VtkGrid explicitQuads{coords3, quads};
    explicitQuads.cell_type = VtkCell::Quad;
    write_vtu(path.string(), explicitQuads, VtkFormat::Ascii);
    CHECK(readVtu(path)["types"].values == std::vector<double>{9, 9});

    // Triangles, lines
    IntMatrix tris(1, 3), lines(1, 2);
    tris << 1, 2, 5;
    lines << 1, 6;
    write_vtu(path.string(), VtkGrid{coords, tris}, VtkFormat::Binary);
    CHECK(readVtu(path)["types"].values == std::vector<double>{5});
    write_vtu(path.string(), VtkGrid{coords, lines}, VtkFormat::Appended);
    CHECK(readVtu(path)["types"].values == std::vector<double>{3});

    std::filesystem::remove(path);
}

TEST_CASE("write_pvtu: pieces of a slab partition", "[vtk]")
{
    BoxMesh m = box_mesh(4, 1, 1, 4.0, 1.0, 1.0);
    ColVec seff = ColVec::LinSpaced(4, 1.0, 4.0);

    // Two pieces of two elements each (all points in both, which ParaView accepts)
    std::vector<std::string> pieces;
    for (int p = 0; p < 2; p++)
    {
        VtkGrid piece{m.coords, m.topo.middleRows(2 * p, 2)};
        piece.cell_data.push_back({"von Mises", seff.segment(2 * p, 2)});
        pieces.push_back("calfem_test_piece_" + std::to_string(p) + ".vtu");
        write_vtu(tempFile(pieces.back()).string(), piece);
        CHECK(readVtu(tempFile(pieces.back()))["von Mises"].values == std::vector<double>{2.0 * p + 1, 2.0 * p + 2});
    }

    VtkGrid layout;
    layout.point_data.push_back({"displacement", Matrix(), {"x", "y", "z"}}); // values not needed
    layout.cell_data.push_back({"von Mises", seff});
    auto path = tempFile("calfem_test.pvtu");
    write_pvtu(path.string(), pieces, layout);

    std::string file = readFile(path);
    CHECK(file.find("type=\"PUnstructuredGrid\"") != std::string::npos);
    CHECK(file.find("<Piece Source=\"calfem_test_piece_0.vtu\"/>") != std::string::npos);
    CHECK(file.find("<Piece Source=\"calfem_test_piece_1.vtu\"/>") != std::string::npos);
    CHECK(file.find("Name=\"displacement\" NumberOfComponents=\"3\"") != std::string::npos);
    CHECK(file.find("Name=\"von Mises\" NumberOfComponents=\"1\"") != std::string::npos);
    CHECK(file.find("<PPoints>") != std::string::npos);

    CHECK_THROWS_AS(write_pvtu(path.string(), {}, layout), std::invalid_argument);

    std::filesystem::remove(path);
    for (const auto &p : pieces)
        std::filesystem::remove(tempFile(p));
}

TEST_CASE("write_vtu: invalid input and unwritable files", "[vtk]")
{
    BoxMesh m = box_mesh(1, 1, 1, 1.0, 1.0, 1.0);
    auto path = tempFile("calfem_test_invalid.vtu").string();
    std::filesystem::remove(path);

    VtkGrid badNode{m.coords, m.topo};
    badNode.cells(0, 3) = 9;
    CHECK_THROWS_AS(write_vtu(path, badNode), std::invalid_argument);

    VtkGrid badField{m.coords, m.topo};
    badField.point_data.push_back({"u", Matrix::Zero(3, 3)});
    CHECK_THROWS_AS(write_vtu(path, badField), std::invalid_argument);

    VtkGrid badNames{m.coords, m.topo};
    badNames.cell_data.push_back({"s", Matrix::Zero(1, 2), {"a"}});
    CHECK_THROWS_AS(write_vtu(path, badNames), std::invalid_argument);

    VtkGrid badType{m.coords, m.topo};
    badType.cell_type = VtkCell::Tetra;
    CHECK_THROWS_AS(write_vtu(path, badType), std::invalid_argument);

    VtkGrid fiveNodes{m.coords, m.topo.leftCols(5)};
    CHECK_THROWS_AS(write_vtu(path, fiveNodes), std::invalid_argument);

    CHECK_FALSE(std::filesystem::exists(path)); // nothing written for invalid input

    auto missingDir = (std::filesystem::temp_directory_path() / "calfem_no_such_dir" / "x.vtu").string();
    CHECK_THROWS_AS(write_vtu(missingDir, VtkGrid{m.coords, m.topo}), std::runtime_error);
    CHECK_THROWS_AS(write_pvtu(missingDir, {"a.vtu"}, VtkGrid()), std::runtime_error);
}
