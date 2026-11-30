"""Seekable HTTP range reader, so that zipfile can list and extract single members of a remote zip file."""
import io, time, urllib.request, zipfile


class RemoteFile(io.RawIOBase):
    def __init__(self, url):
        self.url = url; self.pos = 0
        self.size = int(urllib.request.urlopen(urllib.request.Request(url, method='HEAD'), timeout=60).headers['Content-Length'])

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, offset, whence=0):
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self, b):
        if self.pos >= self.size:
            return 0
        end = min(self.size, self.pos + len(b)) - 1
        for attempt in range(8):          # the PRIDE FTP drops connections often; retry the same range
            try:
                d = urllib.request.urlopen(urllib.request.Request(self.url, headers={'Range': 'bytes=%d-%d' % (self.pos, end)}),
                                           timeout=120).read()
                if len(d) == end - self.pos + 1:
                    break
            except Exception:
                if attempt == 7:
                    raise
            time.sleep(5 * (attempt + 1))
        b[:len(d)] = d; self.pos += len(d)
        return len(d)


def open_zip(url):
    return zipfile.ZipFile(io.BufferedReader(RemoteFile(url), buffer_size=1 << 20))
