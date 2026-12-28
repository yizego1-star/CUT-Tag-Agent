"""Experiment verification and its local evidence images."""

import base64
import binascii
import hashlib
import json
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from .hospital_pair_review import PENDING


FIELDS = {
    'cell_type': 120,
    'target': 120,
    'antibody': 160,
    'condition': 160,
    'group': 120,
    'biological_replicate': 120,
    'notes': 1600,
}
MAX_IMAGES = 4
MAX_IMAGE_BYTES = 4 * 1024 * 1024
MAX_TOTAL_IMAGE_BYTES = 8 * 1024 * 1024
MAX_CONTEXT_REQUEST = 4 * ((MAX_TOTAL_IMAGE_BYTES + 2) // 3) + 65536
IMAGE_ID = r'[0-9a-f]{64}'
IMAGE_TYPES = {'image/png', 'image/jpeg', 'image/webp'}
STATE_FIELDS = {'values', 'confirmed', 'images', 'updated_at'}


def checked_context(values):
    if not isinstance(values, dict) or values.keys() - FIELDS.keys():
        raise ValueError('实验信息包含未支持的字段')
    result = {}
    for name, value in values.items():
        if not isinstance(value, str) or len(value) > FIELDS[name] or '\x00' in value:
            raise ValueError('实验信息的内容格式有误或超出长度限制')
        value = value.strip()
        if value:
            result[name] = value
    return result


def confirmations(values):
    if (not isinstance(values, list)
            or any(not isinstance(key, str) or key not in PENDING for key in values)
            or len(set(values)) != len(values)):
        raise ValueError('核对状态格式有误')
    return sorted(values)


def checked_image(item):
    if not isinstance(item, dict) or set(item) != {'name', 'base64'}:
        raise ValueError('图像资料格式有误')
    name, encoded = item['name'], item['base64']
    if (not isinstance(name, str) or not 1 <= len(name.strip()) <= 160
            or any(ord(ch) < 32 or ch in '/\\' for ch in name)):
        raise ValueError('图像文件名格式有误')
    if not isinstance(encoded, str) or len(encoded) > 4 * ((MAX_IMAGE_BYTES + 2) // 3):
        raise ValueError('单张图像最多 4 MB')
    try:
        data = base64.b64decode(encoded, validate=True)
    except (ValueError, binascii.Error):
        raise ValueError('无法读取图像资料') from None
    if not 0 < len(data) <= MAX_IMAGE_BYTES:
        raise ValueError('单张图像最多 4 MB')
    if data.startswith(b'\x89PNG\r\n\x1a\n') and data[12:16] == b'IHDR':
        mime = 'image/png'
    elif data.startswith(b'\xff\xd8\xff') and data.endswith(b'\xff\xd9'):
        mime = 'image/jpeg'
    elif data.startswith(b'RIFF') and data[8:12] == b'WEBP':
        mime = 'image/webp'
    else:
        raise ValueError('图像支持 PNG、JPEG 和 WebP')
    return {'id': hashlib.sha256(data).hexdigest(), 'name': name.strip(), 'bytes': len(data), 'mime': mime}, data


def write_private(path, data):
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('wb', dir=path.parent, prefix='.sample-', delete=False) as out:
        temporary = Path(out.name)
        try:
            out.write(data)
            out.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def with_revision(record):
    content = {key: record[key] for key in ('values', 'confirmed', 'images')}
    if 'peak_setting' in record:
        content['peak_setting'] = record['peak_setting']
    revision = hashlib.sha256(json.dumps(content, sort_keys=True).encode()).hexdigest()
    return {**record, 'revision': revision}


class SampleContext:
    def __init__(self, root, identity):
        key = hashlib.sha256(json.dumps(identity, ensure_ascii=True).encode()).hexdigest()
        folder = root / '.local' / 'sample_context'
        self.path = folder / f'{key}.json'
        self.assets = folder / key
        if self.path.resolve() != self.path or self.path.is_symlink() or self.assets.resolve() != self.assets:
            raise ValueError('实验信息存放位置无效')

    def inherit(self, previous, *, new_result=False):
        if not self.path.exists() and previous.path.exists():
            record = previous.read()
            for image in record['images']:
                identifier = image['id']
                path, _ = previous.image(identifier)
                write_private(self.assets / identifier, path.read_bytes())
            if new_result:
                # Keep sample-level evidence, but never sign off a new IGV image,
                # control pairing, or spike-in calculation on the user's behalf.
                record['confirmed'] = [key for key in record['confirmed']
                                       if key in ('target_antibody', 'biological_replicates')]
                data = {key: record[key] for key in STATE_FIELDS}
                write_private(self.path, (json.dumps(data, ensure_ascii=False, indent=2) + '\n').encode())
            else:
                write_private(self.path, previous.path.read_bytes())

    def read(self):
        raw = {}
        if self.path.exists():
            if self.path.stat().st_size > 32 * 1024:
                raise ValueError('保存的实验信息超出长度限制')
            raw = json.loads(self.path.read_text(encoding='utf-8'))
        if not isinstance(raw, dict) or set(raw) not in (STATE_FIELDS, STATE_FIELDS | {'peak_setting'}):
            return with_revision({'values': checked_context(raw), 'confirmed': [], 'images': [], 'updated_at': None})
        if 'peak_setting' in raw:
            setting = raw['peak_setting']
            if (not isinstance(setting, dict) or set(setting) != {'basis', 'mode'}
                    or not isinstance(setting['basis'], str) or not re.fullmatch(IMAGE_ID, setting['basis'])
                    or setting['mode'] not in ('narrow', 'broad')):
                raise ValueError('保存的首算峰型记录无效。')
        images = raw['images']
        if (not isinstance(images, list) or len(images) > MAX_IMAGES
                or any(not isinstance(item, dict) or set(item) != {'id', 'name', 'bytes', 'mime'}
                       or not isinstance(item['id'], str) or not re.fullmatch(IMAGE_ID, item['id'])
                       or not isinstance(item['name'], str) or len(item['name']) > 160
                       or not isinstance(item['mime'], str) or item['mime'] not in IMAGE_TYPES
                       or type(item['bytes']) is not int or not 0 < item['bytes'] <= MAX_IMAGE_BYTES for item in images)):
            raise ValueError('图像资料记录无效')
        return with_revision({**raw, 'values': checked_context(raw['values']), 'confirmed': confirmations(raw['confirmed'])})

    def save(self, changes, *, peak_setting=None):
        current = self.read()
        attachments = {}
        if isinstance(changes, dict) and set(changes) == {'values', 'confirmed', 'revision', 'keep_images', 'new_images'}:
            if changes['revision'] != current['revision']:
                raise ValueError('这份记录已在其他窗口更新。请关闭后重新打开再核对。')
            values = checked_context(changes['values'])
            confirmed = confirmations(changes['confirmed'])
            keep, new = changes['keep_images'], changes['new_images']
            existing = {item['id']: item for item in current['images']}
            if (not isinstance(keep, list) or any(not isinstance(key, str) or key not in existing for key in keep)
                    or len(set(keep)) != len(keep) or not isinstance(new, list) or len(new) > MAX_IMAGES):
                raise ValueError('图像资料清单有误')
            selected = {key: existing[key] for key in keep}
            for item in new:
                image, binary = checked_image(item)
                key = image['id']
                if key not in selected:
                    selected[key] = image
                    attachments[key] = binary
            images = list(selected.values())
            if len(images) > MAX_IMAGES or sum(item['bytes'] for item in images) > MAX_TOTAL_IMAGE_BYTES:
                raise ValueError('最多保留 4 张图像，总大小最多 8 MB')
        else:
            values, confirmed, images = checked_context(changes), current['confirmed'], current['images']
            if any(values.get(k) != current['values'].get(k) for k in ('group', 'biological_replicate', 'condition', 'cell_type')):
                confirmed = [key for key in confirmed if key != 'biological_replicates']

        record = {'values': values, 'confirmed': confirmed, 'images': images,
                  'updated_at': datetime.now(timezone.utc).isoformat()}
        if peak_setting is None and all(values.get(k) == current['values'].get(k) for k in ('target', 'antibody')):
            peak_setting = current.get('peak_setting')
        if peak_setting:
            record['peak_setting'] = peak_setting
        snapshot = with_revision(record)
        if snapshot['revision'] == current['revision']:
            return current
        encoded_record = (json.dumps(record, ensure_ascii=False, indent=2) + '\n').encode()
        destinations = {self.assets / identifier: binary for identifier, binary in attachments.items()}
        if any(path.resolve() != path for path in destinations):
            raise ValueError('图像存放位置无效')
        for destination, binary in destinations.items():
            write_private(destination, binary)
        write_private(self.path, encoded_record)
        retained = {item['id'] for item in images}
        for item in current['images']:
            if item['id'] not in retained:
                try:
                    (self.assets / item['id']).unlink(missing_ok=True)
                except OSError:
                    pass
        return snapshot

    def image(self, identifier):
        item = next((item for item in self.read()['images'] if item['id'] == identifier), None)
        path = self.assets / identifier
        if not item or path.resolve() != path or not path.is_file() or path.stat().st_size != item['bytes']:
            raise ValueError('找不到这张实验图像')
        return path, item['mime']

    def review_material(self, record):
        """Read the saved revision for the loopback model, without file names or paths."""
        encoded = []
        if sum(item['bytes'] for item in record['images']) > MAX_TOTAL_IMAGE_BYTES:
            raise ValueError('本次实验图像超过 8 MB')
        for item in record['images']:
            path = self.assets / item['id']
            if path.resolve() != path or not path.is_file():
                raise ValueError('找不到待复核的实验图片，请重新添加')
            with path.open('rb') as stream:
                data = stream.read(MAX_IMAGE_BYTES + 1)
            if len(data) != item['bytes'] or hashlib.sha256(data).hexdigest() != item['id']:
                raise ValueError('实验图片与保存的记录不一致，请重新添加')
            encoded.append(base64.b64encode(data).decode('ascii'))
        return {'values': record['values'], 'images': encoded}
