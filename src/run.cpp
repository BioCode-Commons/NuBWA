#include "run.h"

#include "bam_output.h"
#ifdef BWAOPT_BAM_SORT
#include "bam_sort.h"
#endif
#include "fastmap.h"
#include "run_trace.h"
#include "publish_file.h"

#include <algorithm>
#include <cerrno>
#include <charconv>
#include <climits>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char **environ;

namespace {

namespace fs = std::filesystem;

void run_usage()
{
    fprintf(stderr,
            "Usage: nubwa run -t N --ref INDEX_PREFIX (--sra RUN.sra | --fq R1 R2)\n"
            "                 [-R READ_GROUP] --sort coordinate -o OUT.bam --tmp DIR\n"
            "                 [-K BASES] [--sort-memory SIZE] [--level 0..9] [--csi] [--trace]\n"
#ifdef BWAOPT_BAM_SORT
            "                 [--arena-memory SIZE] [--thread-budget shared|adaptive] [--samtools-sort]\n"
#endif
            "\n"
            "SIZE is bytes or an integer with a K, M or G suffix.\n"
            "The default spill buffer is 1G.\n"
#ifdef BWAOPT_BAM_SORT
            "The default BAI arena budget uses available memory, up to 8G.\n"
            "Use --arena-memory 0 to spill from the start.\n"
#endif
            "The default compression level is 6. Output paths must be new.\n");
}

int number(std::string_view text, int min, int max, const char *name)
{
    int value;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() ||
        value < min || value > max)
        throw std::runtime_error(std::string(name) + " is out of range");
    return value;
}

size_t memory_size(std::string_view text, const char *option, bool allow_zero = false)
{
    size_t scale = 1;
    if (!text.empty()) {
        switch (text.back()) {
            case 'K': case 'k': scale = size_t{1} << 10; break;
            case 'M': case 'm': scale = size_t{1} << 20; break;
            case 'G': case 'g': scale = size_t{1} << 30; break;
        }
        if (scale > 1) text.remove_suffix(1);
    }
    size_t value;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || value > SIZE_MAX / scale ||
        (value * scale < (size_t{1} << 20) && !(allow_zero && value == 0)))
        throw std::runtime_error(std::string(option) + (allow_zero ? " must be zero or at least 1 MiB"
                                                                  : " must be at least 1 MiB"));
    return value * scale;
}

struct Options {
    int threads = 1;
    int batch_bases = 0;
    int level = 6;
    size_t memory = size_t{1} << 30;
    bool csi = false;
    bool trace = false;
    bool adaptive = false;
#ifdef BWAOPT_BAM_SORT
    bool samtools = false;
    std::optional<size_t> arena_memory;
#endif
    bool sra = false;
    std::string ref, first, second, read_group, output, tmp;
};

Options parse_options(int argc, char *argv[])
{
    Options options;
    std::string sort;
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        const auto value = [&]() -> const char * {
            if (++i == argc || !*argv[i])
                throw std::runtime_error(std::string(arg) + " needs a value");
            return argv[i];
        };
        if (arg == "-t") options.threads = number(value(), 1, MAX_THREADS, "-t");
        else if (arg == "-K") options.batch_bases = number(value(), 1, INT_MAX, "-K");
        else if (arg == "--ref") options.ref = value();
        else if (arg == "-R") options.read_group = value();
        else if (arg == "--sort") sort = value();
        else if (arg == "-o") options.output = value();
        else if (arg == "--tmp") options.tmp = value();
        else if (arg == "--level") options.level = number(value(), 0, 9, "--level");
        else if (arg == "--sort-memory") options.memory = memory_size(value(), "--sort-memory");
        else if (arg == "--csi") options.csi = true;
        else if (arg == "--trace") options.trace = true;
#ifdef BWAOPT_BAM_SORT
        else if (arg == "--arena-memory") options.arena_memory = memory_size(value(), "--arena-memory", true);
        else if (arg == "--thread-budget") {
            const std::string_view budget = value();
            if (budget != "shared" && budget != "adaptive")
                throw std::runtime_error("--thread-budget must be shared or adaptive");
            options.adaptive = budget == "adaptive";
        }
        else if (arg == "--samtools-sort") options.samtools = true;
#endif
        else if (arg == "--sra" || arg == "--fq") {
            if (!options.first.empty())
                throw std::runtime_error("specify one of --sra or --fq");
            options.sra = arg == "--sra";
            options.first = value();
            if (!options.sra) options.second = value();
        } else {
            throw std::runtime_error("unknown option " + std::string(arg));
        }
    }
    if (sort != "coordinate" || options.ref.empty() || options.first.empty() ||
        options.output.empty() || options.output == "-" || options.tmp.empty())
        throw std::runtime_error("require --ref, --sra or --fq, --sort coordinate, -o and --tmp");
#ifdef BWAOPT_BAM_SORT
    if (options.samtools && options.adaptive)
        throw std::runtime_error("adaptive budgeting requires the integrated sorter");
#endif
#ifndef NUBWA_SRA
    if (options.sra) throw std::runtime_error("--sra requires a build with SRA input (WITH_SRA=1, which needs ncbi-vdb)");
#endif
    return options;
}

[[noreturn]] void system_error(const char *operation, int code = errno)
{
    throw std::system_error(code, std::generic_category(), operation);
}

class TempDirectory {
public:
    explicit TempDirectory(const fs::path &parent)
    {
        std::string name = (fs::absolute(parent) / ".nubwa-run.XXXXXX").string();
        if (!mkdtemp(name.data())) system_error("create run directory");
        path = std::move(name);
    }

    ~TempDirectory()
    {
        std::error_code error;
        fs::remove_all(path, error);
    }

    fs::path path;
};

constexpr int run_signals[] = {SIGHUP, SIGINT, SIGTERM};
volatile sig_atomic_t run_signal = 0;
volatile sig_atomic_t run_child = 0;

void forward_run_signal(int signal)
{
    const int saved_errno = errno;
    run_signal = signal;
    if (run_child > 0) kill(run_child, signal);
    errno = saved_errno;
}

class RunSignals {
public:
    RunSignals()
    {
        run_signal = 0;
        struct sigaction action{};
        action.sa_handler = forward_run_signal;
        sigemptyset(&action.sa_mask);
        for (int signal : run_signals) {
            if (sigaction(signal, &action, &previous[count]) != 0) {
                const int error = errno;
                restore();
                system_error("install run signal handler", error);
            }
            ++count;
        }
    }

    ~RunSignals() { restore(); }

    void restore()
    {
        while (count) {
            --count;
            sigaction(run_signals[count], &previous[count], nullptr);
        }
    }

private:
    struct sigaction previous[sizeof(run_signals) / sizeof(*run_signals)]{};
    size_t count = 0;
};

template<class Work>
int run_in_child(RunSignals &signals, Work work)
{
    // Keep the temporary directories in the supervisor. Alignment can exit
    // directly from a worker on fatal errors, bypassing C++ destructors.
    if (run_signal) return 128 + run_signal;
    sigset_t blocked, original;
    sigemptyset(&blocked);
    for (int signal : run_signals) sigaddset(&blocked, signal);
    if (sigprocmask(SIG_BLOCK, &blocked, &original) != 0)
        system_error("block run signals");
    const pid_t child = fork();
    if (child < 0) {
        const int error = errno;
        sigprocmask(SIG_SETMASK, &original, nullptr);
        system_error("start BAM pipeline", error);
    }
    if (child == 0) {
        signals.restore();
        for (int signal : run_signals) std::signal(signal, SIG_DFL);
        sigprocmask(SIG_SETMASK, &original, nullptr);
        try {
            std::_Exit(work());
        } catch (const std::exception &error) {
            fprintf(stderr, "[E::run] %s\n", error.what());
            std::_Exit(1);
        }
    }

    run_child = child;
    if (run_signal) kill(child, run_signal);
    sigprocmask(SIG_SETMASK, &original, nullptr);
    int status;
    pid_t done;
    do {
        done = waitpid(child, &status, 0);
    } while (done < 0 && errno == EINTR);
    run_child = 0;
    if (done < 0) system_error("wait for BAM pipeline");
    if (run_signal) return 128 + run_signal;
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    const int signal = WTERMSIG(status);
    fprintf(stderr, "[E::run] BAM pipeline terminated by signal %d\n", signal);
    return 128 + signal;
}

class SamtoolsSort final : public BamOutput {
public:
    explicit SamtoolsSort(std::vector<std::string> args)
    {
        std::vector<char *> argv;
        for (auto &arg : args) argv.push_back(arg.data());
        argv.push_back(nullptr);

        int pipe_fds[2];
        if (pipe2(pipe_fds, O_CLOEXEC) != 0) system_error("create sort pipe");
        posix_spawn_file_actions_t actions;
        int status = posix_spawn_file_actions_init(&actions);
        if (!status) {
            status = posix_spawn_file_actions_adddup2(&actions, pipe_fds[0], STDIN_FILENO);
            if (!status)
                status = posix_spawnp(&pid, "samtools", &actions, nullptr, argv.data(), environ);
            posix_spawn_file_actions_destroy(&actions);
        }
        close(pipe_fds[0]);
        if (status) {
            close(pipe_fds[1]);
            system_error("start samtools sort", status);
        }
        stream = fdopen(pipe_fds[1], "wb");
        if (!stream) {
            const int error = errno;
            close(pipe_fds[1]);
            wait();
            system_error("open sort pipe", error);
        }
        signal_handler = std::signal(SIGPIPE, SIG_IGN);
    }

    ~SamtoolsSort() override
    {
        if (stream) fclose(stream);
        if (pid > 0) wait();
        std::signal(SIGPIPE, signal_handler);
    }

    void write(const void *data, size_t size) override
    {
        if (!write_failed && fwrite(data, 1, size, stream) != size) write_failed = true;
    }

    void finish()
    {
        const int status = fclose(stream);
        stream = nullptr;
        if (wait() != 0) throw std::runtime_error("samtools sort failed");
        if (status != 0 || write_failed) throw std::runtime_error("could not write BAM to samtools sort");
    }

private:
    int wait()
    {
        int status = 0;
        pid_t done;
        do {
            done = waitpid(pid, &status, 0);
        } while (done < 0 && errno == EINTR);
        pid = -1;
        return done < 0 || !WIFEXITED(status) ? -1 : WEXITSTATUS(status);
    }

    FILE *stream = nullptr;
    pid_t pid = -1;
    void (*signal_handler)(int) = SIG_DFL;
    bool write_failed = false;
};

int align(const Options &options, BamOutput &output, RunTrace &trace, BamSorter *sorter = nullptr)
{
    const int workers = options.threads;
    const int decoders = options.sra ? std::clamp(workers - 5, 1, std::max(3, 3 * workers / 16)) : 2;
    std::vector<std::string> args{"mem", "-t", std::to_string(workers)};
    if (options.batch_bases) args.insert(args.end(), {"-K", std::to_string(options.batch_bases)});
    if (!options.read_group.empty()) args.insert(args.end(), {"-R", options.read_group});
    args.insert(args.end(), {"--", options.ref, options.first});
    if (!options.sra) args.push_back(options.second);
    std::vector<char *> argv;
    for (auto &arg : args) argv.push_back(arg.data());
    argv.push_back(nullptr);

    const RunAlignment alignment{output, trace, decoders, options.sra, sorter};
    fprintf(stderr, "[run] threads=%d align_max=%d decode=%d budget=%s\n",
            workers, workers, decoders, options.adaptive ? "adaptive" : "shared");
    return main_mem(args.size(), argv.data(), &alignment);
}

void publish(const fs::path &bam, const fs::path &index, const fs::path &output,
             const fs::path &output_index)
{
    if (const int error = publish_file::move_no_replace(index.c_str(), output_index.c_str()))
        system_error("publish BAM index", error);
    if (const int error = publish_file::move_no_replace(bam.c_str(), output.c_str())) {
        unlink(output_index.c_str());
        system_error("publish BAM", error);
    }
}

} // namespace

int main_run(int argc, char *argv[])
{
    if (argc == 2 && (std::string_view(argv[1]) == "--help" || std::string_view(argv[1]) == "-h")) {
        run_usage();
        return 0;
    }
    try {
        const Options options = parse_options(argc, argv);
        RunTrace trace(options.trace, options.adaptive);
        const fs::path output = fs::absolute(options.output);
        const std::string index_ext = options.csi ? ".csi" : ".bai";
        const fs::path index = output.string() + index_ext;
        if (fs::exists(output) || fs::exists(index))
            throw std::runtime_error("output or index already exists");

        RunSignals signals;
        TempDirectory staging(output.parent_path()), scratch(options.tmp);
        const auto bam = staging.path / "out.bam";
        const auto bam_index = staging.path / ("out.bam" + index_ext);

        const int status = run_in_child(signals, [&] {
#ifdef BWAOPT_BAM_SORT
            if (!options.samtools) {
                BamSorter sorter(scratch.path.string(), options.memory, &trace,
                                 options.csi ? std::optional<size_t>{0} : options.arena_memory,
                                 options.threads);
                const int aligned = align(options, sorter, trace, &sorter);
                if (aligned != 0) return aligned;
                sorter.finish(bam.string(), bam_index.string(), options.level, options.threads, options.csi);
                // The files are closed. Let process exit reclaim the arena
                // while the supervisor handles publication and scratch cleanup.
                std::_Exit(0);
            }
#endif
            SamtoolsSort sorter({"samtools", "sort", "--no-PG", "--write-index", "-O", "bam",
                                 "-@", std::to_string(options.threads), "-m", std::to_string(options.memory),
                                 "-l", std::to_string(options.level), "-T", (scratch.path / "spill").string(),
                                 "-o", bam.string() + "##idx##" + bam_index.string(), "-"});
            const int aligned = align(options, sorter, trace);
            if (aligned != 0) return aligned;
            sorter.finish();
            return 0;
        });
        if (status != 0) return status;
        if (run_signal) return 128 + run_signal;
        RunStage publication(&trace, "publish", false, 0);
        publish(bam, bam_index, output, index);
        return 0;
    } catch (const std::exception &error) {
        fprintf(stderr, "[E::run] %s\n", error.what());
        return 1;
    }
}
