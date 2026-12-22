//
// CALFEM C++ library
// Copyright (c) 1999-2026 Division of Structural Mechanics, Lund University
//
// Written by Jonas Lindemann
//
// SPDX-License-Identifier: MIT
// See the LICENSE file in the project root for full license information.

// Shared helpers for the benchmark programs (serial now; OpenMP, MPI and CUDA versions later):
// command line options, wall-clock timing, peak memory, and result records written as JSON or
// appended to a CSV file. Timing and printing live here, in the programs: the library never prints.

#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#pragma comment(lib, "psapi.lib")
#else
#include <sys/resource.h>
#endif

namespace bench {

// ---- Command line ----
//
// Options are "--name value" or "--name" (a flag). Every option must be declared with a default
// before parse(); unknown options are an error.
class Args {
public:
    void option(const std::string &name, const std::string &defaultValue, const std::string &help)
    {
        m_values[name] = defaultValue;
        m_order.push_back({name, help});
    }

    void flag(const std::string &name, const std::string &help)
    {
        m_flags[name] = false;
        m_order.push_back({name, help});
    }

    // Returns false (after printing the usage) for --help
    bool parse(int argc, char **argv)
    {
        m_program = argc > 0 ? argv[0] : "bench";
        for (int i = 1; i < argc; i++)
        {
            std::string arg = argv[i];
            if (arg == "--help" || arg == "-h")
            {
                usage();
                return false;
            }
            if (arg.rfind("--", 0) != 0)
                throw std::invalid_argument("unexpected argument '" + arg + "'");
            std::string name = arg.substr(2);
            if (m_flags.count(name))
                m_flags[name] = true;
            else if (m_values.count(name))
            {
                if (i + 1 >= argc)
                    throw std::invalid_argument("option --" + name + " needs a value");
                m_values[name] = argv[++i];
                m_given[name] = true;
            }
            else
                throw std::invalid_argument("unknown option --" + name + " (see --help)");
        }
        return true;
    }

    void usage() const
    {
        std::printf("Usage: %s [options]\n\n", m_program.c_str());
        for (const auto &[name, help] : m_order)
        {
            std::string left = "--" + name + (m_values.count(name) ? " <" + m_values.at(name) + ">" : "");
            std::printf("  %-28s %s\n", left.c_str(), help.c_str());
        }
    }

    std::string str(const std::string &name) const
    {
        return m_values.at(name);
    }
    int integer(const std::string &name) const
    {
        return std::stoi(m_values.at(name));
    }
    double real(const std::string &name) const
    {
        return std::stod(m_values.at(name));
    }
    bool isSet(const std::string &name) const
    {
        return m_flags.count(name) ? m_flags.at(name) : m_given.count(name) > 0;
    }

private:
    std::string m_program;
    std::map<std::string, std::string> m_values;
    std::map<std::string, bool> m_flags;
    std::map<std::string, bool> m_given;
    std::vector<std::pair<std::string, std::string>> m_order;
};

// Splits "a,b,c" into its parts
inline std::vector<std::string> split(const std::string &s, char sep = ',')
{
    std::vector<std::string> parts;
    std::stringstream ss(s);
    std::string part;
    while (std::getline(ss, part, sep))
        if (!part.empty())
            parts.push_back(part);
    return parts;
}

// ---- Timing ----

class Timer {
public:
    Timer() : m_start(std::chrono::steady_clock::now())
    {
    }

    double seconds() const
    {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - m_start).count();
    }

private:
    std::chrono::steady_clock::time_point m_start;
};

// Wall-clock times of named phases over repeated runs (in the order the phases were first added)
class PhaseTimes {
public:
    void add(const std::string &phase, double seconds)
    {
        if (!m_times.count(phase))
            m_order.push_back(phase);
        m_times[phase].push_back(seconds);
    }

    const std::vector<std::string> &phases() const
    {
        return m_order;
    }

    double min(const std::string &phase) const
    {
        const auto &t = m_times.at(phase);
        return *std::min_element(t.begin(), t.end());
    }

    double mean(const std::string &phase) const
    {
        const auto &t = m_times.at(phase);
        double s = 0.0;
        for (double v : t)
            s += v;
        return s / static_cast<double>(t.size());
    }

private:
    std::vector<std::string> m_order;
    std::map<std::string, std::vector<double>> m_times;
};

// ---- Memory ----

// Peak resident set size of the process in bytes (0 if unknown)
inline std::int64_t peakRssBytes()
{
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc)))
        return static_cast<std::int64_t>(pmc.PeakWorkingSetSize);
    return 0;
#else
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0)
        return 0;
#if defined(__APPLE__)
    return static_cast<std::int64_t>(usage.ru_maxrss); // bytes
#else
    return static_cast<std::int64_t>(usage.ru_maxrss) * 1024; // kilobytes
#endif
#endif
}

// ---- Result records ----
//
// A flat list of key/value pairs, written as a JSON object or a CSV row with the same keys, so the
// output of all benchmark programs can be collected in one table.
class Record {
public:
    void add(const std::string &key, const std::string &value)
    {
        m_items.push_back({key, Value{quote(value), value}});
    }
    void add(const std::string &key, const char *value)
    {
        add(key, std::string(value));
    }
    void add(const std::string &key, double value)
    {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.10g", value);
        m_items.push_back({key, Value{buf, buf}});
    }
    void add(const std::string &key, std::int64_t value)
    {
        m_items.push_back({key, Value{std::to_string(value), std::to_string(value)}});
    }
    void add(const std::string &key, int value)
    {
        add(key, static_cast<std::int64_t>(value));
    }
    void add(const std::string &key, bool value)
    {
        m_items.push_back({key, Value{value ? "true" : "false", value ? "true" : "false"}});
    }
    // A full-precision value (checksums)
    void addExact(const std::string &key, double value)
    {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.17g", value);
        m_items.push_back({key, Value{buf, buf}});
    }

    std::string json(const std::string &indent = "  ") const
    {
        std::string s = "{\n";
        for (std::size_t i = 0; i < m_items.size(); i++)
            s += indent + "  " + quote(m_items[i].first) + ": " + m_items[i].second.json +
                 (i + 1 < m_items.size() ? ",\n" : "\n");
        return s + indent + "}";
    }

    std::string csvHeader() const
    {
        std::string s;
        for (std::size_t i = 0; i < m_items.size(); i++)
            s += (i ? "," : "") + m_items[i].first;
        return s;
    }

    std::string csvRow() const
    {
        std::string s;
        for (std::size_t i = 0; i < m_items.size(); i++)
        {
            const std::string &v = m_items[i].second.csv;
            bool needsQuotes = v.find_first_of(",\"\n") != std::string::npos;
            s += (i ? "," : "") + (needsQuotes ? quote(v) : v);
        }
        return s;
    }

private:
    struct Value {
        std::string json;
        std::string csv;
    };

    static std::string quote(const std::string &s)
    {
        std::string q = "\"";
        for (char c : s)
        {
            if (c == '"' || c == '\\')
                q += '\\';
            q += c;
        }
        return q + "\"";
    }

    std::vector<std::pair<std::string, Value>> m_items;
};

// Writes the records as a JSON array
inline void writeJson(const std::string &filename, const std::vector<Record> &records)
{
    std::ofstream out(filename);
    if (!out)
        throw std::runtime_error("cannot open " + filename + " for writing");
    out << "[\n";
    for (std::size_t i = 0; i < records.size(); i++)
        out << "  " << records[i].json() << (i + 1 < records.size() ? ",\n" : "\n");
    out << "]\n";
}

// Appends the records to a CSV file, with a header line if the file is new or empty. A header
// that differs from the existing one is an error (the columns would not match).
inline void appendCsv(const std::string &filename, const std::vector<Record> &records)
{
    if (records.empty())
        return;

    std::string existingHeader;
    {
        std::ifstream in(filename);
        if (in)
            std::getline(in, existingHeader);
    }

    std::string header = records.front().csvHeader();
    if (!existingHeader.empty() && existingHeader != header)
        throw std::runtime_error(filename + " has different columns; use a new CSV file");

    std::ofstream out(filename, std::ios::app);
    if (!out)
        throw std::runtime_error("cannot open " + filename + " for writing");
    if (existingHeader.empty())
        out << header << "\n";
    for (const Record &r : records)
        out << r.csvRow() << "\n";
}

} // namespace bench
