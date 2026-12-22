//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

#include <calfem/vtk.h>

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace calfem {

namespace {

const char *byteOrder()
{
    const std::uint16_t one = 1;
    unsigned char first;
    std::memcpy(&first, &one, 1);
    return first == 1 ? "LittleEndian" : "BigEndian";
}

std::string escapeXml(const std::string &s)
{
    std::string out;
    for (char c : s)
    {
        switch (c)
        {
        case '&': out += "&amp;"; break;
        case '<': out += "&lt;"; break;
        case '>': out += "&gt;"; break;
        case '"': out += "&quot;"; break;
        default: out += c;
        }
    }
    return out;
}

void base64(std::ostream &out, const unsigned char *data, std::size_t n)
{
    static const char table[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::size_t i = 0;
    for (; i + 2 < n; i += 3)
    {
        std::uint32_t v = (std::uint32_t(data[i]) << 16) | (std::uint32_t(data[i + 1]) << 8) | data[i + 2];
        out << table[(v >> 18) & 63] << table[(v >> 12) & 63] << table[(v >> 6) & 63] << table[v & 63];
    }
    if (i + 1 == n)
    {
        std::uint32_t v = std::uint32_t(data[i]) << 16;
        out << table[(v >> 18) & 63] << table[(v >> 12) & 63] << "==";
    }
    else if (i + 2 == n)
    {
        std::uint32_t v = (std::uint32_t(data[i]) << 16) | (std::uint32_t(data[i + 1]) << 8);
        out << table[(v >> 18) & 63] << table[(v >> 12) & 63] << table[(v >> 6) & 63] << '=';
    }
}

// One DataArray: its XML attributes and its values as bytes
struct Array {
    std::string type; // Float64, Int64, UInt8
    std::string name;
    int components = 1;
    std::vector<std::string> componentNames;
    std::vector<unsigned char> bytes;
};

template <typename T> Array makeArray(const std::string &type, const std::string &name, int components,
                                      const std::vector<T> &values)
{
    Array a;
    a.type = type;
    a.name = name;
    a.components = components;
    a.bytes.resize(values.size() * sizeof(T));
    if (!values.empty())
        std::memcpy(a.bytes.data(), values.data(), a.bytes.size());
    return a;
}

Array fieldArray(const VtkField &field, Eigen::Index rows, const char *kind)
{
    if (field.values.rows() != rows)
        throw std::invalid_argument("write_vtu: " + std::string(kind) + " field '" + field.name + "' has " +
                                    std::to_string(field.values.rows()) + " rows, expected " + std::to_string(rows) +
                                    ".");
    if (field.values.cols() < 1)
        throw std::invalid_argument("write_vtu: " + std::string(kind) + " field '" + field.name +
                                    "' has no components.");
    if (!field.components.empty() && static_cast<Eigen::Index>(field.components.size()) != field.values.cols())
        throw std::invalid_argument("write_vtu: " + std::string(kind) + " field '" + field.name + "' has " +
                                    std::to_string(field.values.cols()) + " components but " +
                                    std::to_string(field.components.size()) + " component names.");

    // Row by row (VTK interleaves the components)
    std::vector<double> v(static_cast<std::size_t>(field.values.size()));
    std::size_t k = 0;
    for (Eigen::Index r = 0; r < field.values.rows(); r++)
        for (Eigen::Index c = 0; c < field.values.cols(); c++)
            v[k++] = field.values(r, c);

    Array a = makeArray("Float64", field.name, static_cast<int>(field.values.cols()), v);
    a.componentNames = field.components;
    return a;
}

void writeAttributes(std::ostream &out, const Array &a)
{
    out << "type=\"" << a.type << "\"";
    if (!a.name.empty())
        out << " Name=\"" << escapeXml(a.name) << "\"";
    out << " NumberOfComponents=\"" << a.components << "\"";
    for (std::size_t i = 0; i < a.componentNames.size(); i++)
        out << " ComponentName" << i << "=\"" << escapeXml(a.componentNames[i]) << "\"";
}

void writeAscii(std::ostream &out, const Array &a)
{
    if (a.type == "Float64")
    {
        std::size_t n = a.bytes.size() / 8;
        out << std::setprecision(17);
        for (std::size_t i = 0; i < n; i++)
        {
            double v;
            std::memcpy(&v, a.bytes.data() + 8 * i, 8);
            out << (i % 6 == 0 ? "\n          " : " ") << v;
        }
    }
    else if (a.type == "Int64")
    {
        std::size_t n = a.bytes.size() / 8;
        for (std::size_t i = 0; i < n; i++)
        {
            std::int64_t v;
            std::memcpy(&v, a.bytes.data() + 8 * i, 8);
            out << (i % 12 == 0 ? "\n          " : " ") << v;
        }
    }
    else // UInt8
    {
        for (std::size_t i = 0; i < a.bytes.size(); i++)
            out << (i % 24 == 0 ? "\n          " : " ") << int(a.bytes[i]);
    }
    out << "\n        ";
}

// Writes the arrays of one section (<Points>, <Cells>, <PointData>, <CellData>)
void writeArrays(std::ostream &out, const std::vector<Array> &arrays, VtkFormat format, std::uint64_t &offset)
{
    for (const Array &a : arrays)
    {
        out << "        <DataArray ";
        writeAttributes(out, a);

        switch (format)
        {
        case VtkFormat::Ascii:
            out << " format=\"ascii\">";
            writeAscii(out, a);
            out << "</DataArray>\n";
            break;
        case VtkFormat::Binary: {
            // Uncompressed: the UInt64 byte count and the data encoded together
            std::vector<unsigned char> block(8 + a.bytes.size());
            std::uint64_t n = a.bytes.size();
            std::memcpy(block.data(), &n, 8);
            if (!a.bytes.empty())
                std::memcpy(block.data() + 8, a.bytes.data(), a.bytes.size());
            out << " format=\"binary\">\n          ";
            base64(out, block.data(), block.size());
            out << "\n        </DataArray>\n";
            break;
        }
        case VtkFormat::Appended:
            out << " format=\"appended\" offset=\"" << offset << "\"/>\n";
            offset += 8 + a.bytes.size();
            break;
        }
    }
}

VtkCell deduceCellType(Eigen::Index nodesPerCell, Eigen::Index dims)
{
    switch (nodesPerCell)
    {
    case 2: return VtkCell::Line;
    case 3: return VtkCell::Triangle;
    case 4: return dims == 3 ? VtkCell::Tetra : VtkCell::Quad;
    case 6: return VtkCell::QuadraticTriangle;
    case 8: return dims == 3 ? VtkCell::Hexahedron : VtkCell::QuadraticQuad;
    default:
        throw std::invalid_argument("write_vtu: no cell type for " + std::to_string(nodesPerCell) +
                                    " nodes per cell; set VtkGrid::cell_type.");
    }
}

int nodesOf(VtkCell type)
{
    switch (type)
    {
    case VtkCell::Line: return 2;
    case VtkCell::Triangle: return 3;
    case VtkCell::Quad: return 4;
    case VtkCell::Tetra: return 4;
    case VtkCell::Hexahedron: return 8;
    case VtkCell::QuadraticTriangle: return 6;
    case VtkCell::QuadraticQuad: return 8;
    default: return 0;
    }
}

void checkStream(const std::ofstream &out, const std::string &caller, const std::string &filename, bool opened)
{
    if (!out)
        throw std::runtime_error(caller + ": " + (opened ? "failed to write " : "cannot open ") + filename +
                                 (opened ? "." : " for writing."));
}

} // namespace

void write_vtu(const std::string &filename, const VtkGrid &grid, VtkFormat format)
{
    const Matrix &P = grid.points;
    const IntMatrix &C = grid.cells;
    Eigen::Index npoints = P.rows(), ncells = C.rows(), nodesPerCell = C.cols();

    if (P.cols() < 1 || P.cols() > 3)
        throw std::invalid_argument("write_vtu: points must have 1, 2 or 3 columns.");
    if (ncells > 0 && nodesPerCell < 1)
        throw std::invalid_argument("write_vtu: cells has no columns.");

    VtkCell type = grid.cell_type;
    if (ncells > 0)
    {
        if (type == VtkCell::Auto)
            type = deduceCellType(nodesPerCell, P.cols());
        else if (nodesOf(type) != nodesPerCell)
            throw std::invalid_argument("write_vtu: cell type " + std::to_string(static_cast<int>(type)) + " has " +
                                        std::to_string(nodesOf(type)) + " nodes, cells has " +
                                        std::to_string(nodesPerCell) + " columns.");
    }

    // Geometry and topology
    std::vector<double> xyz(static_cast<std::size_t>(npoints) * 3, 0.0);
    for (Eigen::Index n = 0; n < npoints; n++)
        for (Eigen::Index c = 0; c < P.cols(); c++)
            xyz[3 * n + c] = P(n, c);

    std::vector<std::int64_t> connectivity(static_cast<std::size_t>(ncells * nodesPerCell));
    std::vector<std::int64_t> offsets(static_cast<std::size_t>(ncells));
    std::vector<std::uint8_t> types(static_cast<std::size_t>(ncells), static_cast<std::uint8_t>(type));
    std::size_t k = 0;
    for (Eigen::Index e = 0; e < ncells; e++)
    {
        for (Eigen::Index a = 0; a < nodesPerCell; a++)
        {
            int node = C(e, a);
            if (node < 1 || node > npoints)
                throw std::invalid_argument("write_vtu: node " + std::to_string(node) + " in cell row " +
                                            std::to_string(e + 1) + " is outside 1.." + std::to_string(npoints) +
                                            ".");
            connectivity[k++] = node - 1;
        }
        offsets[e] = static_cast<std::int64_t>(k);
    }

    std::vector<Array> points{makeArray("Float64", "Points", 3, xyz)};
    std::vector<Array> cells{makeArray("Int64", "connectivity", 1, connectivity),
                             makeArray("Int64", "offsets", 1, offsets), makeArray("UInt8", "types", 1, types)};
    std::vector<Array> pointData, cellData;
    for (const VtkField &f : grid.point_data)
        pointData.push_back(fieldArray(f, npoints, "point"));
    for (const VtkField &f : grid.cell_data)
        cellData.push_back(fieldArray(f, ncells, "cell"));

    std::ofstream out(filename, std::ios::binary);
    checkStream(out, "write_vtu", filename, false);

    std::uint64_t offset = 0;
    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"" << byteOrder()
        << "\" header_type=\"UInt64\">\n"
        << "  <UnstructuredGrid>\n"
        << "    <Piece NumberOfPoints=\"" << npoints << "\" NumberOfCells=\"" << ncells << "\">\n";
    out << "      <PointData>\n";
    writeArrays(out, pointData, format, offset);
    out << "      </PointData>\n      <CellData>\n";
    writeArrays(out, cellData, format, offset);
    out << "      </CellData>\n      <Points>\n";
    writeArrays(out, points, format, offset);
    out << "      </Points>\n      <Cells>\n";
    writeArrays(out, cells, format, offset);
    out << "      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n";

    if (format == VtkFormat::Appended)
    {
        // Same order as the DataArray elements above
        out << "  <AppendedData encoding=\"raw\">\n   _";
        for (const auto *section : {&pointData, &cellData, &points, &cells})
            for (const Array &a : *section)
            {
                std::uint64_t n = a.bytes.size();
                out.write(reinterpret_cast<const char *>(&n), 8);
                out.write(reinterpret_cast<const char *>(a.bytes.data()), static_cast<std::streamsize>(n));
            }
        out << "\n  </AppendedData>\n";
    }
    out << "</VTKFile>\n";

    out.flush();
    checkStream(out, "write_vtu", filename, true);
}

void write_pvtu(const std::string &filename, const std::vector<std::string> &pieces, const VtkGrid &grid)
{
    if (pieces.empty())
        throw std::invalid_argument("write_pvtu: no pieces.");

    auto declare = [](std::ostream &out, const std::vector<VtkField> &fields) {
        for (const VtkField &f : fields)
        {
            Array a;
            a.type = "Float64";
            a.name = f.name;
            // The values may be left empty: then the component names (or one component)
            Eigen::Index nc = f.values.cols() > 0 ? f.values.cols() : static_cast<Eigen::Index>(f.components.size());
            a.components = static_cast<int>(nc > 0 ? nc : 1);
            a.componentNames = f.components;
            out << "      <PDataArray ";
            writeAttributes(out, a);
            out << "/>\n";
        }
    };

    std::ofstream out(filename, std::ios::binary);
    checkStream(out, "write_pvtu", filename, false);

    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"PUnstructuredGrid\" version=\"1.0\" byte_order=\"" << byteOrder()
        << "\" header_type=\"UInt64\">\n"
        << "  <PUnstructuredGrid GhostLevel=\"0\">\n"
        << "    <PPointData>\n";
    declare(out, grid.point_data);
    out << "    </PPointData>\n    <PCellData>\n";
    declare(out, grid.cell_data);
    out << "    </PCellData>\n"
        << "    <PPoints>\n      <PDataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\"/>\n"
        << "    </PPoints>\n";
    for (const std::string &piece : pieces)
        out << "    <Piece Source=\"" << escapeXml(piece) << "\"/>\n";
    out << "  </PUnstructuredGrid>\n</VTKFile>\n";

    out.flush();
    checkStream(out, "write_pvtu", filename, true);
}

} // namespace calfem
