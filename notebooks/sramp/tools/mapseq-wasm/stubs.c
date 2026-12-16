/* Linux calls eutils links against that Emscripten does not provide. MAPseq's search
   never reaches them; a call fails as it would on a system without them. */
#include <errno.h>
#include <sys/sysinfo.h>

int sysinfo(struct sysinfo *info) {
  (void)info;
  errno = ENOSYS;
  return -1;
}
