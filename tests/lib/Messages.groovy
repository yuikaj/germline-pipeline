// Text that a failed run printed, without the script of the failed task.
// Nextflow prints errors to stdout or stderr, depending on where it runs. It may also print the
// script, which holds every possible error message and would make a check pass for the wrong reason.
class Messages {
    static String of(run) {
        (run.stdout + run.stderr).join('\n').replaceAll(/(?s)Command executed:.*?Command exit status:/, '')
    }
}
